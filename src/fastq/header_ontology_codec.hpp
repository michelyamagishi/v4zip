#pragma once
#include "detail/bytes.hpp"
#include "fastq/fasta_header_ontology.hpp"
#include "ontology/snp_residual_coder.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace v4zip::fastq {

class HeaderOntologyCodec {
    static constexpr std::size_t kMaxColumns = 64;
    static constexpr std::size_t kDictSize = 4096;

    static bool is_delimiter(std::uint8_t c) noexcept {
        switch (c) {
            case ' ': case '\t': case ':': case '/': case '.':
            case '_': case '-': case ',': case ';': case '=':
            case '(': case ')': case '[': case ']': case '|':
                return true;
            default:
                return false;
        }
    }

    static bool parse_nonneg_int(std::string_view sv, std::int64_t& val) noexcept {
        if (sv.empty() || sv.size() > 15u) return false;
        std::int64_t acc = 0;
        for (char ch : sv) {
            const auto u = static_cast<unsigned char>(ch);
            if (u < '0' || u > '9') return false;
            acc = acc * 10 + (u - '0');
        }
        val = acc;
        return true;
    }

    static std::uint64_t zigzag_enc(std::int64_t v) noexcept {
        return v < 0 ? (static_cast<std::uint64_t>(-(v + 1)) * 2ull + 1ull)
                     : (static_cast<std::uint64_t>(v) * 2ull);
    }

    static std::int64_t zigzag_dec(std::uint64_t zz) noexcept {
        return (zz & 1ull) ? (-static_cast<std::int64_t>(zz >> 1u) - 1)
                           : static_cast<std::int64_t>(zz >> 1u);
    }

    struct RingDictionary {
        std::array<std::string, kDictSize> words;
        std::unordered_map<std::string, std::size_t> index;
        std::size_t next = 0;

        void insert(const std::string& w) {
            if (w.empty()) return;
            const auto old = index.find(words[next]);
            if (old != index.end() && old->second == next) index.erase(old);
            words[next] = w;
            index[w] = next;
            next = (next + 1u) % kDictSize;
        }
    };

    static Bytes encode_canon_col(const std::vector<std::int64_t>& vals) {
        if (vals.empty()) return {};
        const std::vector<std::uint8_t> empty_flags;

        Bytes raw2;
        std::int64_t p = 0, pd = 0;
        for (auto v : vals) {
            const std::int64_t d1 = v - p;
            detail::varint(raw2, zigzag_enc(d1 - pd));
            pd = d1; p = v;
        }
        Bytes p2 = detail::pack(raw2);
        Bytes cand_best;
        cand_best.push_back(2u);
        detail::varint(cand_best, raw2.size());
        cand_best.insert(cand_best.end(), p2.begin(), p2.end());

        std::vector<std::uint32_t> zz1;
        zz1.reserve(vals.size());
        bool fit32 = true;
        p = 0;
        for (auto v : vals) {
            const std::uint64_t z = zigzag_enc(v - p);
            p = v;
            if (z > 0xFFFFFFFFull) { fit32 = false; break; }
            zz1.push_back(static_cast<std::uint32_t>(z));
        }
        if (fit32) {
            Bytes g1 = ontology::SnpGapStreamCodec::encode_gaps(zz1, empty_flags);
            Bytes c1;
            c1.push_back(1u);
            c1.insert(c1.end(), g1.begin(), g1.end());
            if (c1.size() < cand_best.size()) cand_best = std::move(c1);
        }

        const auto [mn_it, mx_it] = std::minmax_element(vals.begin(), vals.end());
        const std::int64_t min_v = *mn_it;
        const std::int64_t span = *mx_it - min_v;
        if (min_v >= 0 && span <= 65535) {
            std::vector<std::uint32_t> hi_vec(vals.size()), lo_vec(vals.size());
            for (std::size_t i = 0; i < vals.size(); ++i) {
                const auto off = static_cast<std::uint32_t>(vals[i] - min_v);
                hi_vec[i] = off >> 8u;
                lo_vec[i] = off & 255u;
            }
            Bytes enc_hi = ontology::SnpGapStreamCodec::encode_gaps(hi_vec, empty_flags);
            Bytes enc_lo = ontology::SnpGapStreamCodec::encode_gaps(lo_vec, empty_flags);
            Bytes c0;
            c0.push_back(0u);
            detail::varint(c0, static_cast<std::uint64_t>(min_v));
            detail::varint(c0, enc_hi.size());
            c0.insert(c0.end(), enc_hi.begin(), enc_hi.end());
            c0.insert(c0.end(), enc_lo.begin(), enc_lo.end());
            if (c0.size() < cand_best.size()) cand_best = std::move(c0);
        }
        return cand_best;
    }

    static std::vector<std::int64_t> decode_canon_col(const Bytes& buf, std::size_t count) {
        std::vector<std::int64_t> out;
        if (count == 0u) {
            if (!buf.empty()) detail::fail("unexpected bytes in empty canonical numeric column");
            return out;
        }
        if (buf.empty()) detail::fail("missing canonical numeric column");
        out.resize(count);
        std::size_t pos = 0;
        const unsigned mode = buf[pos++];
        if (mode == 2u) {
            const std::size_t rsz = detail::read_size(buf, pos);
            if (rsz > count * 10u + 16u) detail::fail("excessive numeric mode-2 column");
            const Bytes raw = detail::unpack(buf.data() + pos, buf.size() - pos, rsz);
            std::size_t rp = 0;
            std::int64_t p = 0, pd = 0;
            for (std::size_t i = 0; i < count; ++i) {
                const std::int64_t d2 = zigzag_dec(detail::read_uint64(raw, rp));
                const std::int64_t d1 = pd + d2;
                const std::int64_t v = p + d1;
                if (v < 0) detail::fail("negative canonical numeric field");
                out[i] = v; pd = d1; p = v;
            }
            if (rp != raw.size()) detail::fail("trailing mode-2 numeric bytes");
            return out;
        }
        if (mode == 1u) {
            const Bytes sub(buf.begin() + 1, buf.end());
            ontology::SnpGapStreamReader rdr(sub, count, 0xFFFFFFFFull);
            std::int64_t p = 0;
            for (std::size_t i = 0; i < count; ++i) {
                const std::int64_t v = p + zigzag_dec(rdr.next_gap(false));
                if (v < 0) detail::fail("negative mode-1 numeric field");
                out[i] = v; p = v;
            }
            rdr.finish();
            return out;
        }
        if (mode == 0u) {
            const std::uint64_t min_v = detail::read_uint64(buf, pos);
            const std::size_t hi_sz = detail::read_size(buf, pos);
            if (hi_sz > buf.size() - pos || min_v > 999999999999999ull) detail::fail("corrupted mode-0 numeric column");
            const Bytes hi_b(buf.begin() + static_cast<std::ptrdiff_t>(pos),
                             buf.begin() + static_cast<std::ptrdiff_t>(pos + hi_sz));
            const Bytes lo_b(buf.begin() + static_cast<std::ptrdiff_t>(pos + hi_sz), buf.end());
            ontology::SnpGapStreamReader r_hi(hi_b, count, 255u);
            ontology::SnpGapStreamReader r_lo(lo_b, count, 255u);
            for (std::size_t i = 0; i < count; ++i) {
                const std::uint32_t hi = r_hi.next_gap(false);
                const std::uint32_t lo = r_lo.next_gap(false);
                if (hi > 255u || lo > 255u) detail::fail("mode-0 byte plane overflow");
                out[i] = static_cast<std::int64_t>(min_v + ((hi << 8u) | lo));
            }
            r_hi.finish(); r_lo.finish();
            return out;
        }
        detail::fail("unknown canonical numeric column mode");
    }

    static Bytes encode_columnar(const Bytes& input, const std::vector<std::size_t>& lengths) {
        Bytes schema_flags, field_counts, delims, ops, padded_nums, refs, lit_lens, lit_bytes;
        std::array<std::vector<std::int64_t>, kMaxColumns> col_canon{};

        std::array<std::string, kMaxColumns> prev_str{};
        std::array<bool, kMaxColumns> has_prev_str{};
        std::array<std::int64_t, kMaxColumns> prev_pad_num{};
        RingDictionary dict;

        Bytes prev_schema;
        std::size_t cursor = 0;
        std::int64_t prev_fc = 0;

        for (std::size_t rec_len : lengths) {
            const std::size_t end = cursor + rec_len;
            if (end > input.size()) detail::fail("header record exceeds input");
            if (rec_len == 0u) {
                schema_flags.push_back(2u);
                continue;
            }

            const std::uint8_t prefix_delim = input[cursor];
            std::size_t p = cursor + 1u;
            std::vector<std::string_view> tokens;
            std::vector<std::uint8_t> seps;
            tokens.reserve(16); seps.reserve(16);

            while (p <= end) {
                const std::size_t tok_start = p;
                while (p < end && !is_delimiter(input[p])) ++p;
                tokens.emplace_back(reinterpret_cast<const char*>(input.data() + tok_start), p - tok_start);
                seps.push_back((p < end) ? input[p] : 0u);
                if (p == end) break;
                ++p;
            }

            Bytes row_ops;
            row_ops.reserve(tokens.size());

            for (std::size_t col = 0; col < tokens.size(); ++col) {
                const std::string_view sv = tokens[col];
                const std::string s(sv);

                if (col < kMaxColumns && has_prev_str[col] && prev_str[col] == s) {
                    row_ops.push_back(0u);
                    continue;
                }

                std::int64_t num_val = 0;
                const bool is_num = (col < kMaxColumns) && parse_nonneg_int(sv, num_val);
                const bool is_canon = is_num && (sv.size() == 1u || sv[0] != '0') && (std::to_string(num_val) == sv);

                if (is_canon) {
                    row_ops.push_back(1u);
                    col_canon[col].push_back(num_val);
                    prev_str[col] = s;
                    has_prev_str[col] = true;
                    continue;
                }
                if (is_num) {
                    row_ops.push_back(2u);
                    padded_nums.push_back(static_cast<std::uint8_t>(sv.size()));
                    detail::varint(padded_nums, zigzag_enc(num_val - prev_pad_num[col]));
                    prev_pad_num[col] = num_val;
                    prev_str[col] = s;
                    has_prev_str[col] = true;
                    continue;
                }

                const auto it = dict.index.find(s);
                if (it != dict.index.end() && s.size() >= 3u) {
                    row_ops.push_back(3u);
                    detail::varint(refs, it->second);
                } else {
                    row_ops.push_back(4u);
                    detail::varint(lit_lens, s.size());
                    lit_bytes.insert(lit_bytes.end(), s.begin(), s.end());
                    dict.insert(s);
                }
                if (col < kMaxColumns) { prev_str[col] = s; has_prev_str[col] = true; }
            }

            Bytes cur_schema;
            cur_schema.reserve(1u + seps.size() + row_ops.size());
            cur_schema.push_back(prefix_delim);
            cur_schema.insert(cur_schema.end(), seps.begin(), seps.end());
            cur_schema.insert(cur_schema.end(), row_ops.begin(), row_ops.end());

            if (!prev_schema.empty() && cur_schema == prev_schema) {
                schema_flags.push_back(1u);
            } else {
                schema_flags.push_back(0u);
                const auto fc = static_cast<std::int64_t>(tokens.size());
                detail::varint(field_counts, zigzag_enc(fc - prev_fc));
                prev_fc = fc;
                delims.push_back(prefix_delim);
                delims.insert(delims.end(), seps.begin(), seps.end());
                ops.insert(ops.end(), row_ops.begin(), row_ops.end());
                prev_schema = std::move(cur_schema);
            }
            cursor = end;
        }

        std::size_t active_cols = 0;
        std::array<Bytes, kMaxColumns> enc_cols{};
        for (std::size_t c = 0; c < kMaxColumns; ++c) {
            if (!col_canon[c].empty()) {
                active_cols = c + 1u;
                enc_cols[c] = encode_canon_col(col_canon[c]);
            }
        }

        Bytes meta;
        for (const Bytes* b : {&schema_flags, &field_counts, &delims, &ops, &padded_nums, &refs, &lit_lens, &lit_bytes}) {
            detail::varint(meta, b->size());
        }
        for (const Bytes* b : {&schema_flags, &field_counts, &delims, &ops, &padded_nums, &refs, &lit_lens, &lit_bytes}) {
            meta.insert(meta.end(), b->begin(), b->end());
        }
        const Bytes packed_meta = detail::pack(meta);

        Bytes frame;
        frame.push_back(0u);
        detail::varint(frame, meta.size());
        detail::varint(frame, packed_meta.size());
        detail::varint(frame, active_cols);
        for (std::size_t c = 0; c < active_cols; ++c) {
            detail::varint(frame, col_canon[c].size());
            detail::varint(frame, enc_cols[c].size());
        }
        frame.insert(frame.end(), packed_meta.begin(), packed_meta.end());
        for (std::size_t c = 0; c < active_cols; ++c) {
            frame.insert(frame.end(), enc_cols[c].begin(), enc_cols[c].end());
        }
        return frame;
    }

    static Bytes decode_columnar(const Bytes& frame, std::size_t fp, const std::vector<std::size_t>& lengths, std::size_t expected_total) {
        const std::size_t meta_raw_sz = detail::read_size(frame, fp);
        const std::size_t meta_enc_sz = detail::read_size(frame, fp);
        const std::size_t active_cols = detail::read_size(frame, fp);
        if (meta_raw_sz > expected_total * 4u + 512u || active_cols > kMaxColumns) {
            detail::fail("excessive header ontology frame");
        }
        std::array<std::size_t, kMaxColumns> c_cnt{}, c_esz{};
        for (std::size_t c = 0; c < active_cols; ++c) {
            c_cnt[c] = detail::read_size(frame, fp);
            c_esz[c] = detail::read_size(frame, fp);
            if (c_cnt[c] > lengths.size()) detail::fail("excessive numeric column count");
        }
        if (meta_enc_sz > frame.size() - fp) detail::fail("truncated header meta stream");
        const Bytes meta = detail::unpack(frame.data() + fp, meta_enc_sz, meta_raw_sz);
        fp += meta_enc_sz;

        std::array<std::vector<std::int64_t>, kMaxColumns> col_vals{};
        std::array<std::size_t, kMaxColumns> col_idx{};
        for (std::size_t c = 0; c < active_cols; ++c) {
            if (c_esz[c] > frame.size() - fp) detail::fail("truncated numeric column payload");
            const Bytes cb(frame.begin() + static_cast<std::ptrdiff_t>(fp),
                           frame.begin() + static_cast<std::ptrdiff_t>(fp + c_esz[c]));
            fp += c_esz[c];
            col_vals[c] = decode_canon_col(cb, c_cnt[c]);
        }
        if (fp != frame.size()) detail::fail("trailing header ontology frame bytes");

        std::size_t mp = 0;
        std::array<std::size_t, 8> sz{}, p{}, e{};
        for (unsigned k = 0; k < 8u; ++k) sz[k] = detail::read_size(meta, mp);
        std::size_t rem = meta.size() - mp;
        for (unsigned k = 0; k < 8u; ++k) {
            if (sz[k] > rem) detail::fail("corrupted header meta sub-stream");
            p[k] = mp; e[k] = mp + sz[k];
            mp += sz[k]; rem -= sz[k];
        }
        if (rem != 0u) detail::fail("trailing header meta bytes");

        std::array<std::string, kMaxColumns> prev_str{};
        std::array<bool, kMaxColumns> has_prev_str{};
        std::array<std::int64_t, kMaxColumns> prev_pad_num{};
        RingDictionary dict;

        std::uint8_t cur_prefix = 0;
        std::vector<std::uint8_t> cur_seps, cur_ops;
        bool has_schema = false;
        std::int64_t prev_fc = 0;

        Bytes out;
        out.reserve(expected_total);

        for (std::size_t rec_len : lengths) {
            if (p[0] >= e[0]) detail::fail("truncated header schema flags");
            const unsigned sflag = meta[p[0]++];
            if (sflag == 2u) {
                if (rec_len != 0u) detail::fail("unexpected empty header flag");
                continue;
            }
            if (rec_len == 0u) detail::fail("expected empty header flag");

            if (sflag == 0u) {
                const std::int64_t fc = prev_fc + zigzag_dec(detail::read_uint64(meta, p[1]));
                if (p[1] > e[1] || fc < 0 || static_cast<std::size_t>(fc) > rec_len + 1u) detail::fail("invalid field count");
                prev_fc = fc;
                const auto ufc = static_cast<std::size_t>(fc);
                if (1u + ufc > e[2] - p[2] || ufc > e[3] - p[3]) detail::fail("truncated header schema");
                cur_prefix = meta[p[2]++];
                cur_seps.assign(meta.begin() + static_cast<std::ptrdiff_t>(p[2]),
                                meta.begin() + static_cast<std::ptrdiff_t>(p[2] + ufc));
                p[2] += ufc;
                cur_ops.assign(meta.begin() + static_cast<std::ptrdiff_t>(p[3]),
                               meta.begin() + static_cast<std::ptrdiff_t>(p[3] + ufc));
                p[3] += ufc;
                has_schema = true;
            } else if (sflag != 1u || !has_schema) {
                detail::fail("invalid header schema flag");
            }

            const std::size_t rec_start_out = out.size();
            out.push_back(cur_prefix);

            for (std::size_t col = 0; col < cur_ops.size(); ++col) {
                const std::uint8_t sep = cur_seps[col];
                const std::uint8_t op = cur_ops[col];
                std::string field;

                if (op == 0u) {
                    if (col >= kMaxColumns || !has_prev_str[col]) detail::fail("invalid header column repeat");
                    field = prev_str[col];
                } else if (op == 1u) {
                    if (col >= active_cols || col_idx[col] >= col_vals[col].size()) detail::fail("numeric column overrun");
                    field = std::to_string(col_vals[col][col_idx[col]++]);
                    prev_str[col] = field;
                    has_prev_str[col] = true;
                } else if (op == 2u) {
                    if (col >= kMaxColumns || p[4] >= e[4]) detail::fail("truncated padded numeric");
                    const unsigned w = meta[p[4]++];
                    if (w == 0u || w > 15u) detail::fail("invalid padded numeric width");
                    const std::int64_t val = prev_pad_num[col] + zigzag_dec(detail::read_uint64(meta, p[4]));
                    if (p[4] > e[4] || val < 0) detail::fail("invalid padded numeric delta");
                    prev_pad_num[col] = val;
                    field = std::to_string(val);
                    if (field.size() < w) field.insert(0u, w - field.size(), '0');
                    prev_str[col] = field;
                    has_prev_str[col] = true;
                } else if (op == 3u) {
                    const std::size_t dref = detail::read_size(meta, p[5]);
                    if (p[5] > e[5] || dref >= kDictSize || dict.words[dref].empty()) detail::fail("invalid dict ref");
                    field = dict.words[dref];
                    if (col < kMaxColumns) { prev_str[col] = field; has_prev_str[col] = true; }
                } else if (op == 4u) {
                    const std::size_t llen = detail::read_size(meta, p[6]);
                    if (p[6] > e[6] || llen > e[7] - p[7]) detail::fail("truncated header literal");
                    field.assign(reinterpret_cast<const char*>(meta.data() + p[7]), llen);
                    p[7] += llen;
                    dict.insert(field);
                    if (col < kMaxColumns) { prev_str[col] = field; has_prev_str[col] = true; }
                } else {
                    detail::fail("unknown header ontology op");
                }

                if (field.size() + (sep != 0u ? 1u : 0u) > expected_total - out.size()) detail::fail("header overflow");
                out.insert(out.end(), field.begin(), field.end());
                if (sep != 0u) out.push_back(sep);
            }
            if (out.size() - rec_start_out != rec_len) detail::fail("restored header record length mismatch");
        }

        for (unsigned k = 0; k < 8u; ++k) {
            if (p[k] != e[k]) detail::fail("unconsumed header meta sub-stream");
        }
        for (std::size_t c = 0; c < active_cols; ++c) {
            if (col_idx[c] != col_vals[c].size()) detail::fail("unconsumed canonical numeric values");
        }
        if (out.size() != expected_total) detail::fail("restored header total size mismatch");
        return out;
    }

public:
    static Bytes encode(const Bytes& input, const std::vector<std::size_t>& lengths) {
        Bytes m0 = encode_columnar(input, lengths);
        Bytes m1 = FastaHeaderOntologyCodec::encode(input, lengths);
        return (m1.size() < m0.size()) ? m1 : m0;
    }

    static Bytes decode(const Bytes& frame, const std::vector<std::size_t>& lengths, std::size_t expected_total) {
        if (frame.empty()) detail::fail("empty header ontology frame");
        const unsigned submode = frame[0];
        if (submode == 0u) return decode_columnar(frame, 1u, lengths, expected_total);
        if (submode == 1u) return FastaHeaderOntologyCodec::decode_body(frame, 1u, lengths, expected_total);
        detail::fail("unknown header ontology submode");
    }
};

}
