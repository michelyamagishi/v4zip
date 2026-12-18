#include "v4zip/archive.hpp"
#include "detail/bytes.hpp"
#include "detail/dna_config.hpp"
#include "detail/quality_coder.hpp"
#include "detail/record_streams.hpp"
#include "detail/side_streams.hpp"
#include "fastq/active_quality_codec.hpp"
#include "fastq/columnar_structure_codec.hpp"
#include "fastq/header_ontology_codec.hpp"
#include <algorithm>
#include <array>
#include <cstring>
#include <future>
#include <limits>

namespace v4zip {
Bytes decode_archive_v1(const Bytes&, std::size_t, bool);
namespace {
using namespace detail;
constexpr std::size_t stream_count = kArchiveStreamCount, header_size = 48 + 32 * stream_count;
constexpr std::array<std::uint8_t, 8> magic{'V', '4', 'Z', 'I', 'P', 'N', 'E', 'W'};

std::uint32_t header_crc_raw(const std::uint8_t* ptr) {
    Bytes header(ptr, ptr + header_size);
    put(header, 40, 0, 4);
    return crc32(header);
}

std::uint32_t header_crc(const Bytes& bytes) { return header_crc_raw(bytes.data()); }

bool bounded(std::uint64_t size, std::size_t original, unsigned factor) {
    return size <= std::numeric_limits<std::size_t>::max() &&
           (size <= 16 || (size - 16) / factor + ((size - 16) % factor != 0) <= original);
}

struct Structure {
    std::vector<std::size_t> identifiers, separators, quality_boundaries;
    std::vector<std::uint8_t> quality_ambig_mask;
    DnaConfig config;
};

Structure check_structure(
    const std::array<Bytes, stream_count>& data,
    const std::array<std::size_t, stream_count>& sizes,
    std::size_t original,
    bool fastq,
    unsigned version,
    bool fasta_continuation,
    bool need_quality_ambig_mask) {
    Structure info;
    const auto& structure = data[structure_stream];
    const auto& ambiguity = data[ambiguity_stream];
    const auto& endings = data[terminator_stream];
    std::size_t pos = 0, lines = 0, out = 0, bases = 0, amb = 0, sequence_length = 0;
    std::array<std::size_t, stream_count> totals{};
    if (fastq && need_quality_ambig_mask) info.quality_ambig_mask.reserve(sizes[quality_stream]);

    while (pos < structure.size()) {
        const unsigned type = structure[pos++];
        if (type > 3 || (fastq ? type != lines % 4 : (type > 1 || (!lines && type != 0 && !fasta_continuation))))
            fail("invalid structural line type");
        const auto length = read_size(structure, pos);
        if (length > original - out || lines >= endings.size() || endings[lines] > 2)
            fail("invalid structural length");
        if (lines && endings[lines - 1] == 0) fail("line follows unterminated line");
        out += length;
        if (endings[lines] > original - out) fail("terminator exceeds original length");
        out += endings[lines];
        if ((type == 0 || type == 2) && !length) fail("empty record identifier");
        if (type == 1) {
            sequence_length = length;
            const auto count = read_size(structure, pos);
            if (count > length || count > sizes[dna_stream] - bases) fail("invalid sequence base count");
            std::size_t q_line_start = 0;
            if (fastq) {
                info.config.record_boundaries.push_back(bases);
                if (need_quality_ambig_mask) {
                    q_line_start = info.quality_ambig_mask.size();
                    info.quality_boundaries.push_back(q_line_start);
                    info.quality_ambig_mask.resize(q_line_start + length, 0u);
                }
            }
            bases += count;
            auto remaining = length - count;
            std::size_t cursor = 0;
            while (remaining) {
                const auto gap = read_size(ambiguity, amb), run = read_varint(ambiguity, amb);
                if (gap > length - cursor || run > length - cursor - gap || run > remaining ||
                    amb == ambiguity.size() || acgt_symbol(ambiguity[amb]) >= 0)
                    fail("invalid ambiguity run");
                if (fastq && need_quality_ambig_mask) {
                    for (std::size_t r = 0; r < run; ++r)
                        info.quality_ambig_mask[q_line_start + cursor + gap + r] = 1u;
                }
                ++amb;
                cursor += gap + run;
                remaining -= run;
            }
        } else {
            if (type == 0 && !fastq && version >= 5) info.config.record_boundaries.push_back(bases);
            const auto stream = type == 0 ? identifier_stream : (type == 2 ? separator_stream : quality_stream);
            if (length > sizes[stream] - totals[stream]) fail("structural stream count differs");
            totals[stream] += length;
            if (type == 0) info.identifiers.push_back(length);
            else if (type == 2) info.separators.push_back(length);
            if (type == 3 && length != sequence_length) fail("quality length differs from sequence");
        }
        ++lines;
    }
    if (out != original || lines != endings.size() || (fastq && lines % 4) ||
        bases != sizes[dna_stream] || amb != ambiguity.size())
        fail("structural totals differ");
    for (auto stream : {identifier_stream, separator_stream, quality_stream}) {
        if (totals[stream] != sizes[stream]) fail("unused side-stream data");
    }
    if (sizes[case_stream] != bases / 8 + (bases % 8 != 0)) fail("invalid case mask size");
    if (bases % 8 && !data[case_stream].empty() && (data[case_stream].back() >> (bases % 8)))
        fail("nonzero case padding");
    return info;
}
}

Bytes compress_archive_frame(
    const Bytes& input,
    bool fastq,
    bool fasta_continuation,
    bool low_memory_mode,
    ontology::PersistentHomologyContext* persistent_homology,
    CompressionProfile profile) {
    const bool stream_opt = (profile == CompressionProfile::StreamOptimized);
    auto raw = decompose_records(input, fastq, fasta_continuation);
    std::array<Bytes, stream_count> encoded;
    std::array<unsigned, stream_count> methods{};
    raw.config.format_version = 5;
    raw.config.low_memory_mode = low_memory_mode;
    raw.config.persistent_homology = persistent_homology;
    raw.config.profile = profile;

    auto pack_side = [&](const Bytes& b) {
        return stream_opt ? pack_stream_optimized(b) : pack(b);
    };

    auto encode_qual = [&] {
        std::pair<Bytes, unsigned> best{pack_side(raw.data[quality_stream]), 1u};
        if (!stream_opt && fastq && !raw.data[quality_stream].empty()) {
            auto q4 = fastq::ActiveQualityCodec::encode(
                raw.data[quality_stream], raw.quality_boundaries, raw.quality_ambig_mask, raw.data[0]);
            if (!q4.empty() && q4.size() < best.first.size()) best = {std::move(q4), 4u};
        }
        return best;
    };

    auto encode_ids = [&] {
        std::array<std::pair<Bytes, unsigned>, 2> res;
        std::array<std::size_t, 2> ids{identifier_stream, separator_stream};
        for (std::size_t k = 0; k < 2; ++k) {
            const auto i = ids[k];
            const auto& rec_lens = (i == identifier_stream) ? raw.identifiers : raw.separators;
            std::pair<Bytes, unsigned> best{pack_side(raw.data[i]), 1u};
            if (!raw.data[i].empty()) {
                const auto tokens = encode_identifiers(raw.data[i], rec_lens);
                const auto packed = pack_side(tokens);
                Bytes m2(8);
                put(m2, 0, tokens.size(), 8);
                m2.insert(m2.end(), packed.begin(), packed.end());
                if (m2.size() < best.first.size()) best = {std::move(m2), 2u};
                if (!stream_opt) {
                    auto m4 = fastq::HeaderOntologyCodec::encode(raw.data[i], rec_lens);
                    if (m4.size() < best.first.size()) best = {std::move(m4), 4u};
                }
            }
            res[k] = std::move(best);
        }
        return res;
    };

    {
        encoded[structure_stream] = pack_side(raw.data[structure_stream]);
        methods[structure_stream] = 1u;
        if (!stream_opt && !raw.data[structure_stream].empty()) {
            auto s_m4 = fastq::ColumnarStructureCodec::encode(raw.data[structure_stream]);
            if (s_m4.size() < encoded[structure_stream].size()) {
                encoded[structure_stream] = std::move(s_m4);
                methods[structure_stream] = 4u;
            }
        }
    }
    for (auto i : {case_stream, ambiguity_stream, terminator_stream}) {
        encoded[i] = pack_side(raw.data[i]);
        methods[i] = 1u;
    }

    if (stream_opt || low_memory_mode || persistent_homology != nullptr) {
        encoded[0] = detail::encode_dna(raw.data[0], raw.config);
        auto qres = encode_qual();
        encoded[quality_stream] = std::move(qres.first);
        methods[quality_stream] = qres.second;
        auto ires = encode_ids();
        encoded[identifier_stream] = std::move(ires[0].first);
        methods[identifier_stream] = ires[0].second;
        encoded[separator_stream] = std::move(ires[1].first);
        methods[separator_stream] = ires[1].second;
    } else {
        auto dna_fut = std::async(std::launch::async, [&] { return detail::encode_dna(raw.data[0], raw.config); });
        auto qual_fut = std::async(std::launch::async, encode_qual);
        auto id_fut = std::async(std::launch::async, encode_ids);
        encoded[0] = dna_fut.get();
        auto qres = qual_fut.get();
        encoded[quality_stream] = std::move(qres.first);
        methods[quality_stream] = qres.second;
        auto ires = id_fut.get();
        encoded[identifier_stream] = std::move(ires[0].first);
        methods[identifier_stream] = ires[0].second;
        encoded[separator_stream] = std::move(ires[1].first);
        methods[separator_stream] = ires[1].second;
    }

    Bytes result(header_size);
    std::copy(magic.begin(), magic.end(), result.begin());
    put(result, 8, 5, 4);
    put(result, 12, fastq ? 1 : 0, 4);
    put(result, 16, input.size(), 8);
    put(result, 24, raw.data[0].size(), 8);
    put(result, 32, crc32(input), 4);
    put(result, 36, stream_count, 4);
    const unsigned frame_flags =
        (fasta_continuation ? 1u : 0u) |
        (persistent_homology ? 2u : 0u) |
        (stream_opt ? 4u : 0u);
    put(result, 44, frame_flags, 4);
    for (std::size_t i = 0; i < stream_count; ++i) {
        const auto at = 48 + 32 * i;
        put(result, at, i + 1, 4);
        put(result, at + 4, methods[i], 4);
        put(result, at + 8, raw.data[i].size(), 8);
        put(result, at + 16, encoded[i].size(), 8);
        put(result, at + 24, crc32(encoded[i]), 4);
    }
    put(result, 40, header_crc(result), 4);
    for (const auto& stream : encoded) result.insert(result.end(), stream.begin(), stream.end());
    return result;
}

Bytes decompress_archive_frame_internal(
    const Bytes& archive,
    std::size_t max_output,
    ontology::HistoricalSequenceStorePort* history_store,
    const ontology::HistoricalSequenceStorePort* read_only_history,
    bool dna_only) {
    if (archive.size() < 12 || !std::equal(magic.begin(), magic.end(), archive.begin()))
        fail("not a new V4ZIP archive (legacy archives require the original tool)");
    const auto version = get(archive, 8, 4);
    if (version == 1) return decode_archive_v1(archive, max_output, dna_only);
    const auto fq_raw = archive.size() >= header_size ? get(archive, 12, 4) : 2;
    const auto flags = archive.size() >= header_size ? get(archive, 44, 4) : 99;
    const bool valid_flags = (flags == 0) ||
        (version >= 5 && (flags & ~7ull) == 0 && (fq_raw == 0 || (flags & 1ull) == 0));
    if ((version < 2 || version > 5) || archive.size() < header_size || fq_raw > 1 ||
        get(archive, 36, 4) != stream_count || !valid_flags)
        fail("unsupported archive version or flags");
    if (get(archive, 40, 4) != header_crc(archive)) fail("archive header checksum mismatch");
    const auto original64 = get(archive, 16, 8), dna64 = get(archive, 24, 8);
    if (original64 > max_output || original64 > std::numeric_limits<std::size_t>::max())
        fail("output exceeds --max-output");
    const auto original = static_cast<std::size_t>(original64);
    if (dna64 > original) fail("invalid DNA count");
    const bool fastq = fq_raw != 0;
    const bool fasta_continuation = (flags & 1ull) != 0;
    const bool stream_opt_frame = (flags & 4ull) != 0;
    std::array<Bytes, stream_count> data;
    std::array<std::size_t, stream_count> sizes{}, offsets{}, lengths{};
    std::array<unsigned, stream_count> methods{};
    std::size_t cursor = header_size;
    for (std::size_t i = 0; i < stream_count; ++i) {
        const std::size_t at = 48 + 32 * i;
        const auto decoded = get(archive, at + 8, 8);
        const auto encoded = get(archive, at + 16, 8);
        const auto method = get(archive, at + 4, 4);
        if (get(archive, at, 4) != i + 1 || get(archive, at + 28, 4) || !bounded(decoded, original, 4))
            fail("invalid stream descriptor");
        const bool ok_v5_method4 = (version >= 5 && method == 4 &&
            (i == structure_stream || i == identifier_stream || i == separator_stream || i == quality_stream));
        if (i == 0 ? method != 0 : (method != 1 &&
            !((i == identifier_stream || i == separator_stream) && method == 2) &&
            !(i == quality_stream && method == 3) && !ok_v5_method4))
            fail("unsupported stream method");
        if (encoded > archive.size() - cursor) fail("truncated archive stream");
        sizes[i] = static_cast<std::size_t>(decoded);
        offsets[i] = cursor;
        lengths[i] = static_cast<std::size_t>(encoded);
        methods[i] = static_cast<unsigned>(method);
        if (get(archive, at + 24, 4) != crc32(archive.data() + cursor, lengths[i]))
            fail("archive stream checksum mismatch");
        cursor += lengths[i];
    }
    if (cursor != archive.size()) fail("trailing archive data");
    if (sizes[0] != dna64 || sizes[quality_stream] > original - static_cast<std::size_t>(dna64))
        fail("invalid stream counts");

    if (methods[structure_stream] == 4) {
        const Bytes s_enc(archive.begin() + static_cast<std::ptrdiff_t>(offsets[structure_stream]),
                          archive.begin() + static_cast<std::ptrdiff_t>(offsets[structure_stream] + lengths[structure_stream]));
        data[structure_stream] = fastq::ColumnarStructureCodec::decode(s_enc, sizes[structure_stream], original);
    } else {
        data[structure_stream] = unpack(
            archive.data() + offsets[structure_stream], lengths[structure_stream], sizes[structure_stream]);
    }
    for (auto i : {case_stream, ambiguity_stream, terminator_stream})
        data[i] = unpack(archive.data() + offsets[i], lengths[i], sizes[i]);

    auto structure = check_structure(
        data, sizes, original, fastq, static_cast<unsigned>(version),
        fasta_continuation, methods[quality_stream] == 4);
    structure.config.format_version = static_cast<unsigned>(version);
    structure.config.history_store = history_store;
    structure.config.read_only_history_store = read_only_history;
    structure.config.profile = stream_opt_frame ? CompressionProfile::StreamOptimized : CompressionProfile::MaxCompression;

    auto decode_dna_stream = [&] {
        const Bytes dna(archive.begin() + static_cast<std::ptrdiff_t>(offsets[0]),
                        archive.begin() + static_cast<std::ptrdiff_t>(offsets[0] + lengths[0]));
        return detail::decode_dna(dna, sizes[0], structure.config);
    };
    if (dna_only) return decode_dna_stream();

    auto decode_qual_non4 = [&] {
        const auto i = quality_stream;
        if (methods[i] == 3) {
            const Bytes encoded(archive.begin() + static_cast<std::ptrdiff_t>(offsets[i]),
                                archive.begin() + static_cast<std::ptrdiff_t>(offsets[i] + lengths[i]));
            return QualityModel::decode(encoded, sizes[i], structure.config.record_boundaries);
        }
        return unpack(archive.data() + offsets[i], lengths[i], sizes[i]);
    };

    std::future<Bytes> dna_fut;
    std::future<Bytes> qual_fut;
    if (!stream_opt_frame) {
        dna_fut = std::async(std::launch::async, decode_dna_stream);
        if (methods[quality_stream] != 4) {
            qual_fut = std::async(std::launch::async, decode_qual_non4);
        }
    }

    for (auto i : {identifier_stream, separator_stream}) {
        const auto& records = i == identifier_stream ? structure.identifiers : structure.separators;
        if (methods[i] == 1) {
            data[i] = unpack(archive.data() + offsets[i], lengths[i], sizes[i]);
        } else {
            const Bytes encoded(archive.begin() + static_cast<std::ptrdiff_t>(offsets[i]),
                                archive.begin() + static_cast<std::ptrdiff_t>(offsets[i] + lengths[i]));
            if (methods[i] == 2) {
                if (encoded.size() < 8) fail("truncated identifier frame");
                const auto n = get(encoded, 0, 8);
                if (!bounded(n, sizes[i], 5)) fail("identifier token size exceeds bound");
                const auto tokens = unpack(encoded.data() + 8, encoded.size() - 8, static_cast<std::size_t>(n));
                data[i] = decode_identifiers(tokens, records, sizes[i]);
            } else if (methods[i] == 4) {
                data[i] = fastq::HeaderOntologyCodec::decode(encoded, records, sizes[i]);
            }
        }
    }
    data[0] = stream_opt_frame ? decode_dna_stream() : dna_fut.get();
    if (methods[quality_stream] == 4) {
        const auto i = quality_stream;
        const Bytes encoded(archive.begin() + static_cast<std::ptrdiff_t>(offsets[i]),
                            archive.begin() + static_cast<std::ptrdiff_t>(offsets[i] + lengths[i]));
        data[quality_stream] = fastq::ActiveQualityCodec::decode(
            encoded, sizes[i], structure.quality_boundaries, structure.quality_ambig_mask, data[0]);
    } else {
        data[quality_stream] = stream_opt_frame ? decode_qual_non4() : qual_fut.get();
    }
    structure = {};
    auto result = restore_records(data, original, fastq);
    if (result.size() != original || crc32(result) != get(archive, 32, 4)) fail("original checksum mismatch");
    return result;
}

}
