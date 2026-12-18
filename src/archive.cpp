#include "v4zip/archive.hpp"
#include "compute/motif_scanner_factory.hpp"
#include "detail/bytes.hpp"
#include "detail/dna_config.hpp"
#include "io/disk_sequence_swap_store.hpp"
#include "ontology/persistent_homology_session.hpp"
#include <filesystem>

#include <algorithm>
#include <array>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <zstd.h>

namespace v4zip {
Bytes decompress_archive_frame_internal(
    const Bytes& archive,
    std::size_t max_output,
    ontology::HistoricalSequenceStorePort* history_store,
    const ontology::HistoricalSequenceStorePort* read_only_history,
    bool dna_only);

namespace {
using namespace detail;
constexpr std::size_t header_size = 96;
constexpr std::array<std::uint8_t, 8> magic{{'V','4','Z','I','P','N','E','W'}};
void check_layout(const Bytes& layout, std::size_t original, std::size_t dna, std::size_t qualities, bool fastq) {
    std::size_t pos = 0, out = 0, bases = 0, quality_count = 0;
    while (pos < layout.size()) {
        const auto type = layout[pos++];
        if (type > 3 || (!fastq && type == 3)) fail("invalid layout token");
        const auto count = read_varint(layout, pos);
        if (count > original - out) fail("layout exceeds original length");
        out += count;
        if (type == 0) {
            if (count > layout.size() - pos) fail("truncated literal");
            pos += count;
        } else if (type == 3) {
            if (count > qualities - quality_count) fail("layout exceeds quality count");
            quality_count += count;
        } else {
            if (count > dna - bases) fail("layout exceeds DNA count");
            bases += count;
        }
    }
    if (out != original || bases != dna || quality_count != qualities) fail("layout counts differ");
}
}

Bytes decode_archive_v1(const Bytes& archive, std::size_t max_output, bool dna_only) {
    if (archive.size() < header_size || !std::equal(magic.begin(), magic.end(), archive.begin()))
        fail("not a new V4ZIP archive (legacy archives require the original tool)");
    if (get(archive, 8, 4) != 1 || get(archive, 12, 4) > 1 || get(archive, 92, 4)) fail("unsupported archive version or flags");
    if (get(archive, 88, 4) != crc32(archive.data(), 88)) fail("archive header checksum mismatch");
    const auto original64 = get(archive, 16, 8);
    if (original64 > max_output || original64 > std::numeric_limits<std::size_t>::max()) fail("output exceeds --max-output");
    const auto original = static_cast<std::size_t>(original64);
    const auto dna64 = get(archive, 24, 8), layout64 = get(archive, 32, 8), quality64 = get(archive, 40, 8);
    if (dna64 > original || quality64 > original - dna64 || (!get(archive, 12, 4) && quality64)) fail("invalid stream counts");
    if (layout64 > std::numeric_limits<std::size_t>::max() || (layout64 / 3 + (layout64 % 3 != 0) > original))
        fail("invalid layout size");
    std::array<std::size_t, 3> offsets{}, sizes{};
    std::size_t pos = header_size;
    for (unsigned i = 0; i < offsets.size(); ++i) {
        const auto n = get(archive, 48 + 8 * i, 8);
        if (n > archive.size() - pos) fail("truncated archive stream");
        offsets[i] = pos;
        sizes[i] = static_cast<std::size_t>(n);
        pos += sizes[i];
    }
    if (pos != archive.size()) fail("trailing archive data");
    for (unsigned i = 0; i < offsets.size(); ++i)
        if (get(archive, 76 + 4 * i, 4) != crc32(archive.data() + offsets[i], sizes[i])) fail("archive stream checksum mismatch");
    const auto layout = unpack(archive.data() + offsets[1], sizes[1], static_cast<std::size_t>(layout64));
    check_layout(layout, original, static_cast<std::size_t>(dna64), static_cast<std::size_t>(quality64), get(archive, 12, 4) != 0);
    const Bytes encoded_dna(archive.begin() + offsets[0], archive.begin() + offsets[0] + sizes[0]);
    auto dna = detail::decode_dna(encoded_dna, static_cast<std::size_t>(dna64), detail::DnaConfig{1, {}, false});
    if (dna.size() != dna64) fail("decoded DNA count differs");
    if (dna_only) {
        for (auto b : dna) {
            if (b > 3) fail("invalid decoded DNA symbol");
        }
        return dna;
    }
    const auto qualities = unpack(archive.data() + offsets[2], sizes[2], static_cast<std::size_t>(quality64));
    Bytes result;
    result.reserve(original);
    std::size_t cursor = 0, base = 0, quality = 0;
    while (cursor < layout.size()) {
        const auto type = layout[cursor++];
        const auto n = read_varint(layout, cursor);
        if (type == 0) {
            result.insert(result.end(), layout.begin() + cursor, layout.begin() + cursor + n);
            cursor += n;
        } else if (type == 3) {
            result.insert(result.end(), qualities.begin() + quality, qualities.begin() + quality + n);
            quality += n;
        } else {
            for (std::size_t i = 0; i < n; ++i) {
                const auto b = dna[base++];
                if (b > 3) fail("invalid decoded DNA symbol");
                result.push_back(static_cast<std::uint8_t>((type == 1 ? "ACGT" : "acgt")[b]));
            }
        }
    }
    if (crc32(result) != get(archive, 72, 4)) fail("original checksum mismatch");
    return result;
}

namespace {
constexpr std::size_t kV2StreamCount = 8;
constexpr std::size_t kV2HeaderSize = 48 + 32 * kV2StreamCount;

std::uint64_t get_raw_le(const std::uint8_t* ptr, std::size_t pos, unsigned n) noexcept {
    std::uint64_t result = 0;
    for (unsigned i = 0; i < n; ++i) result |= std::uint64_t(ptr[pos + i]) << (8 * i);
    return result;
}

std::uint32_t v2_header_crc_raw(const std::uint8_t* ptr) {
    Bytes header(ptr, ptr + kV2HeaderSize);
    put(header, 40, 0, 4);
    return crc32(header);
}
}

ArchiveFrameHeaderInfo inspect_archive_frame_header(
    const std::uint8_t* data,
    std::size_t available_bytes) {
    if (available_bytes < 12 || std::memcmp(data, magic.data(), magic.size()) != 0)
        fail("not a new V4ZIP archive (legacy archives require the original tool)");
    const auto version = static_cast<unsigned>(get_raw_le(data, 8, 4));
    if (version == 1) {
        if (available_bytes < header_size) fail("truncated archive header");
        if (get_raw_le(data, 12, 4) > 1 || get_raw_le(data, 92, 4)) fail("unsupported archive version or flags");
        if (get_raw_le(data, 88, 4) != crc32(data, 88)) fail("archive header checksum mismatch");
        std::uint64_t total = header_size;
        for (unsigned i = 0; i < 3; ++i) {
            const auto sz = get_raw_le(data, 48 + 8 * i, 8);
            if (sz > std::numeric_limits<std::uint64_t>::max() - total) fail("archive size overflow");
            total += sz;
        }
        return {1u, get_raw_le(data, 12, 4) != 0, false, false, get_raw_le(data, 16, 8), total, CompressionProfile::MaxCompression};
    }
    if (version < 2 || version > 5) fail("unsupported archive version or flags");
    if (available_bytes < kV2HeaderSize) fail("truncated archive header");
    const auto fq_raw = get_raw_le(data, 12, 4);
    const auto flags = get_raw_le(data, 44, 4);
    const bool valid_flags = (flags == 0) ||
        (version >= 5 && (flags & ~7ull) == 0 && (fq_raw == 0 || (flags & 1ull) == 0));
    if (fq_raw > 1 || get_raw_le(data, 36, 4) != kV2StreamCount || !valid_flags)
        fail("unsupported archive version or flags");
    if (get_raw_le(data, 40, 4) != v2_header_crc_raw(data)) fail("archive header checksum mismatch");
    std::uint64_t total = kV2HeaderSize;
    for (std::size_t i = 0; i < kV2StreamCount; ++i) {
        const auto enc = get_raw_le(data, 48 + 32 * i + 16, 8);
        if (enc > std::numeric_limits<std::uint64_t>::max() - total) fail("archive size overflow");
        total += enc;
    }
    const auto prof = ((flags & 4ull) != 0)
        ? CompressionProfile::StreamOptimized
        : CompressionProfile::MaxCompression;
    return {version, fq_raw != 0, (flags & 1ull) != 0, (flags & 2ull) != 0, get_raw_le(data, 16, 8), total, prof};
}

Bytes compress_archive(const Bytes& input, bool fastq, CompressionProfile profile) {
    return compress_archive_frame(input, fastq, false, false, nullptr, profile);
}

struct FounderEncodingSession::Impl {
    CompressionProfile profile = CompressionProfile::MaxCompression;
    Bytes founder_frame;
    DecodedFounderStore store;
    std::unique_ptr<ontology::PersistentHomologyContext> homology;
};

FounderEncodingSession::FounderEncodingSession(
    const Bytes& founder_input,
    bool fastq,
    bool fasta_continuation,
    CompressionProfile profile)
    : impl_(std::make_unique<Impl>()) {
    impl_->profile = profile;
    impl_->founder_frame = compress_archive_frame(
        founder_input, fastq, fasta_continuation, false, nullptr, profile);
    const Bytes dna = extract_archive_frame_dna(
        impl_->founder_frame, std::max<std::size_t>(founder_input.size(), 1u));
    impl_->store.reserve_bases(dna.size());
    impl_->homology = std::make_unique<ontology::PersistentHomologyContext>(
        impl_->store, compute::MotifScannerFactory::create_default());
    impl_->homology->seed_and_freeze_founder(dna);
    impl_->store.freeze();
}

FounderEncodingSession::~FounderEncodingSession() = default;
FounderEncodingSession::FounderEncodingSession(FounderEncodingSession&&) noexcept = default;
FounderEncodingSession& FounderEncodingSession::operator=(FounderEncodingSession&&) noexcept = default;

const Bytes& FounderEncodingSession::founder_frame() const noexcept {
    return impl_->founder_frame;
}

const DecodedFounderStore& FounderEncodingSession::founder_store() const noexcept {
    return impl_->store;
}

CompressionProfile FounderEncodingSession::profile() const noexcept {
    return impl_->profile;
}

Bytes FounderEncodingSession::compress_delta_frame(
    const Bytes& delta_input,
    bool fastq,
    bool fasta_continuation,
    bool low_memory_mode) const {
    return compress_archive_frame(
        delta_input, fastq, fasta_continuation, low_memory_mode, impl_->homology.get(), impl_->profile);
}

Bytes extract_archive_frame_dna(const Bytes& frame, std::size_t max_output) {
    return decompress_archive_frame_internal(frame, max_output, nullptr, nullptr, true);
}

DecodedFounderStore build_decoded_founder_store(const Bytes& founder_frame, std::size_t max_output) {
    const Bytes dna = extract_archive_frame_dna(founder_frame, max_output);
    return DecodedFounderStore(dna.data(), dna.size(), true);
}

Bytes decompress_archive_frame(
    const Bytes& frame,
    std::size_t max_output,
    ontology::HistoricalSequenceStorePort* history_store) {
    return decompress_archive_frame_internal(frame, max_output, history_store, nullptr, false);
}

Bytes decompress_archive_frame_with_founder(
    const Bytes& frame,
    std::size_t max_output,
    const DecodedFounderStore& founder_store) {
    return decompress_archive_frame_internal(frame, max_output, nullptr, &founder_store, false);
}

Bytes decompress_archive(const Bytes& archive, std::size_t max_output) {
    if (archive.size() < 12 || !std::equal(magic.begin(), magic.end(), archive.begin()))
        fail("not a new V4ZIP archive (legacy archives require the original tool)");
    const auto first_ver = get(archive, 8, 4);
    if (first_ver < 5) return decompress_archive_frame(archive, max_output);
    const auto first_info = inspect_archive_frame_header(archive.data(), archive.size());
    if (first_info.fasta_continuation) fail("continuation frame cannot be first");
    if (first_info.compressed_frame_bytes == archive.size() && !first_info.persistent_history)
        return decompress_archive_frame(archive, max_output);

    std::unique_ptr<io::DiskBacked2BitSequenceAdapter> swap_store;
    if (first_info.persistent_history) {
        swap_store = std::make_unique<io::DiskBacked2BitSequenceAdapter>(
            std::filesystem::temp_directory_path().string(), nullptr);
    }

    Bytes total_out;
    std::size_t offset = 0;
    std::size_t frame_idx = 0;
    while (offset < archive.size()) {
        if (archive.size() - offset < kV2HeaderSize ||
            !std::equal(magic.begin(), magic.end(), archive.begin() + static_cast<std::ptrdiff_t>(offset)))
            fail("trailing archive data");
        const auto info = inspect_archive_frame_header(archive.data() + offset, archive.size() - offset);
        if (info.version != 5 || info.fastq != first_info.fastq ||
            info.persistent_history != first_info.persistent_history ||
            (frame_idx == 0 && info.fasta_continuation))
            fail("trailing archive data");
        if (info.compressed_frame_bytes > archive.size() - offset) fail("truncated archive stream");
        if (info.original_bytes > max_output - total_out.size()) fail("output exceeds --max-output");
        const Bytes frame(
            archive.begin() + static_cast<std::ptrdiff_t>(offset),
            archive.begin() + static_cast<std::ptrdiff_t>(offset + info.compressed_frame_bytes));
        const auto part = decompress_archive_frame(frame, max_output - total_out.size(), swap_store.get());
        total_out.insert(total_out.end(), part.begin(), part.end());
        offset += static_cast<std::size_t>(info.compressed_frame_bytes);
        ++frame_idx;
    }
    return total_out;
}
}
