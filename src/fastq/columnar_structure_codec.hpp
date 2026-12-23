#pragma once
#include "detail/bytes.hpp"
#include "ontology/snp_residual_coder.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace v4zip::fastq {

class ColumnarStructureCodec {
    static std::uint64_t encode_zigzag(std::int64_t v) noexcept {
        return v < 0 ? (static_cast<std::uint64_t>(-(v + 1)) * 2ull + 1ull)
                     : (static_cast<std::uint64_t>(v) * 2ull);
    }

    static std::int64_t decode_zigzag(std::uint64_t zz) noexcept {
        return (zz & 1ull) ? (-static_cast<std::int64_t>(zz >> 1u) - 1)
                           : static_cast<std::int64_t>(zz >> 1u);
    }

public:
    static Bytes encode(const Bytes& raw_structure) {
        Bytes types;
        std::array<std::vector<std::uint32_t>, 3> type_zz{};
        Bytes amb_diffs;
        std::array<std::int64_t, 3> prev_len{0, 0, 0};
        std::int64_t wrap_len_t1 = 0;
        std::int64_t last_t1_len = 0;
        unsigned prev_type = 255u;

        std::size_t pos = 0;
        std::size_t line_count = 0;
        while (pos < raw_structure.size()) {
            const unsigned type = raw_structure[pos++];
            if (type > 3u) detail::fail("invalid structure type in columnar encoder");
            const std::size_t length = detail::read_size(raw_structure, pos);
            types.push_back(static_cast<std::uint8_t>(type));

            if (type == 3u) {
                if (static_cast<std::int64_t>(length) != last_t1_len) {
                    detail::fail("FASTQ quality structure length differs from sequence");
                }
            } else {
                std::int64_t ref = prev_len[type];
                if (type == 1u && prev_type == 0u && wrap_len_t1 > 0) {
                    ref = wrap_len_t1;
                }
                const std::int64_t dl = static_cast<std::int64_t>(length) - ref;
                prev_len[type] = static_cast<std::int64_t>(length);
                if (type == 1u) {
                    if (prev_type == 0u) wrap_len_t1 = static_cast<std::int64_t>(length);
                    last_t1_len = static_cast<std::int64_t>(length);
                }
                const std::uint64_t zz = encode_zigzag(dl);
                if (zz > 0xFFFFFFFFull) return Bytes(raw_structure.size() + 64u, 0u);
                type_zz[type].push_back(static_cast<std::uint32_t>(zz));
            }

            if (type == 1u) {
                const std::size_t dna_count = detail::read_size(raw_structure, pos);
                if (dna_count > length) detail::fail("invalid DNA count in columnar structure");
                detail::varint(amb_diffs, length - dna_count);
            }
            prev_type = type;
            ++line_count;
        }

        const Bytes packed_types = types.empty() ? Bytes{} : detail::pack(types);
        const Bytes packed_amb = amb_diffs.empty() ? Bytes{} : detail::pack(amb_diffs);
        std::vector<std::uint8_t> dummy_flags;
        std::array<Bytes, 3> enc_lens{};
        for (unsigned t = 0; t < 3u; ++t) {
            enc_lens[t] = ontology::SnpGapStreamCodec::encode_gaps(type_zz[t], dummy_flags);
        }

        Bytes frame;
        detail::varint(frame, line_count);
        detail::varint(frame, packed_types.size());
        detail::varint(frame, amb_diffs.size());
        detail::varint(frame, packed_amb.size());
        for (unsigned t = 0; t < 3u; ++t) {
            detail::varint(frame, type_zz[t].size());
            detail::varint(frame, enc_lens[t].size());
        }
        frame.insert(frame.end(), packed_types.begin(), packed_types.end());
        frame.insert(frame.end(), packed_amb.begin(), packed_amb.end());
        for (unsigned t = 0; t < 3u; ++t) {
            frame.insert(frame.end(), enc_lens[t].begin(), enc_lens[t].end());
        }
        return frame;
    }

    static Bytes decode(const Bytes& frame, std::size_t expected_raw_size, std::size_t max_original) {
        std::size_t fp = 0;
        const std::size_t line_count = detail::read_size(frame, fp);
        const std::size_t pt_sz = detail::read_size(frame, fp);
        const std::size_t amb_raw_sz = detail::read_size(frame, fp);
        const std::size_t pa_sz = detail::read_size(frame, fp);
        std::array<std::size_t, 3> t_cnt{}, t_esz{};
        for (unsigned t = 0; t < 3u; ++t) {
            t_cnt[t] = detail::read_size(frame, fp);
            t_esz[t] = detail::read_size(frame, fp);
        }
        if (line_count > max_original + 4u || amb_raw_sz > expected_raw_size + 16u) {
            detail::fail("excessive columnar structure counts");
        }
        if (pt_sz > frame.size() - fp || pa_sz > frame.size() - fp - pt_sz) {
            detail::fail("truncated columnar structure header streams");
        }
        const Bytes types = line_count == 0u ? Bytes{} : detail::unpack(frame.data() + fp, pt_sz, line_count);
        fp += pt_sz;
        const Bytes amb_diffs = amb_raw_sz == 0u ? Bytes{} : detail::unpack(frame.data() + fp, pa_sz, amb_raw_sz);
        fp += pa_sz;

        std::array<std::unique_ptr<ontology::SnpGapStreamReader>, 3> readers{};
        for (unsigned t = 0; t < 3u; ++t) {
            if (t_esz[t] > frame.size() - fp) detail::fail("truncated columnar length stream");
            const Bytes sub(frame.begin() + static_cast<std::ptrdiff_t>(fp),
                            frame.begin() + static_cast<std::ptrdiff_t>(fp + t_esz[t]));
            fp += t_esz[t];
            readers[t] = std::make_unique<ontology::SnpGapStreamReader>(sub, t_cnt[t], 0xFFFFFFFFull);
        }
        if (fp != frame.size()) detail::fail("trailing columnar structure frame bytes");

        std::array<std::int64_t, 3> prev_len{0, 0, 0};
        std::int64_t wrap_len_t1 = 0;
        std::int64_t last_t1_len = -1;
        unsigned prev_type = 255u;
        std::size_t amb_off = 0;

        Bytes out;
        out.reserve(expected_raw_size);

        for (std::size_t i = 0; i < line_count; ++i) {
            const unsigned type = types[i];
            if (type > 3u) detail::fail("invalid columnar structure line type");
            std::int64_t next_l = 0;
            if (type == 3u) {
                if (last_t1_len < 0) detail::fail("FASTQ quality line before sequence line");
                next_l = last_t1_len;
            } else {
                std::int64_t ref = prev_len[type];
                if (type == 1u && prev_type == 0u && wrap_len_t1 > 0) ref = wrap_len_t1;
                const std::uint32_t zz = readers[type]->next_gap(false);
                next_l = ref + decode_zigzag(zz);
                if (next_l < 0 || static_cast<std::uint64_t>(next_l) > max_original) {
                    detail::fail("invalid decoded line length in columnar structure");
                }
                prev_len[type] = next_l;
                if (type == 1u) {
                    if (prev_type == 0u) wrap_len_t1 = next_l;
                    last_t1_len = next_l;
                }
            }

            const auto length = static_cast<std::size_t>(next_l);
            out.push_back(static_cast<std::uint8_t>(type));
            detail::varint(out, length);
            if (type == 1u) {
                const std::size_t diff = detail::read_size(amb_diffs, amb_off);
                if (diff > length) detail::fail("invalid columnar ambiguity count");
                detail::varint(out, length - diff);
            }
            prev_type = type;
        }
        for (unsigned t = 0; t < 3u; ++t) readers[t]->finish();
        if (amb_off != amb_diffs.size() || out.size() != expected_raw_size) {
            detail::fail("columnar structure decoded size mismatch");
        }
        return out;
    }
};

}
