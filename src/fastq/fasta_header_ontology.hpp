#pragma once
#include "detail/bytes.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace v4zip::fastq {

class FastaHeaderOntologyCodec {
    static constexpr std::size_t kCtxSlots = 512;
    static constexpr std::size_t kDictSize = 4096;
    static constexpr std::size_t kMaxIntra = 64;

    static unsigned char_kind(std::uint8_t c) noexcept {
        if ((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z')) return 1u;
        if (c >= '0' && c <= '9') return 2u;
        return 0u;
    }

    static std::uint32_t hash_sv(std::string_view sv) noexcept {
        std::uint32_t h = 2166136261u;
        for (char ch : sv) {
            h ^= static_cast<unsigned char>(ch);
            h *= 16777619u;
        }
        return h;
    }

    static bool parse_int15(std::string_view sv, std::int64_t& val) noexcept {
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

    static std::uint64_t zz_enc(std::int64_t v) noexcept {
        return v < 0 ? (static_cast<std::uint64_t>(-(v + 1)) * 2ull + 1ull)
                     : (static_cast<std::uint64_t>(v) * 2ull);
    }

    static std::int64_t zz_dec(std::uint64_t z) noexcept {
        return (z & 1ull) ? (-static_cast<std::int64_t>(z >> 1u) - 1)
                          : static_cast<std::int64_t>(z >> 1u);
    }

    struct RingDict {
        std::array<std::string, kDictSize> words;
        std::unordered_map<std::string, std::size_t> idx;
        std::size_t next = 0;

        void insert(const std::string& w) {
            if (w.size() < 3u) return;
            const auto old = idx.find(words[next]);
            if (old != idx.end() && old->second == next) idx.erase(old);
            words[next] = w;
            idx[w] = next;
            next = (next + 1u) % kDictSize;
        }
    };

public:
    static Bytes encode(const Bytes& input, const std::vector<std::size_t>& lengths) {
        Bytes tok_counts, ops, intra_refs, num_widths, num_deltas, dict_refs, lit_lens, lit_bytes;

        std::array<std::string, kCtxSlots> ctx_str{};
        std::array<bool, kCtxSlots> ctx_has_str{};
        std::array<std::int64_t, kCtxSlots> ctx_num{};
        std::array<bool, kCtxSlots> ctx_has_num{};
        RingDict dict;

        std::size_t cursor = 0;
        std::int64_t prev_tc = 0;

        for (std::size_t rec_len : lengths) {
            const std::size_t end = cursor + rec_len;
            if (end > input.size()) detail::fail("FASTA header record exceeds input");

            std::vector<std::string_view> toks;
            toks.reserve(32);
            std::size_t p = cursor;
            while (p < end) {
                const std::size_t s0 = p;
                const unsigned k0 = char_kind(input[p]);
                ++p;
                const std::size_t max_tok = (k0 == 2u) ? 15u : 4096u;
                while (p < end && char_kind(input[p]) == k0 && (p - s0) < max_tok) ++p;
                toks.emplace_back(reinterpret_cast<const char*>(input.data() + s0), p - s0);
            }

            const auto tc = static_cast<std::int64_t>(toks.size());
            detail::varint(tok_counts, zz_enc(tc - prev_tc));
            prev_tc = tc;

            std::vector<std::string> intra;
            intra.reserve(kMaxIntra);
            std::uint32_t h_alpha = 1u;
            std::uint32_t h_punct = 2u;
            unsigned prev_kind = 3u;

            for (std::size_t ti = 0; ti < toks.size(); ++ti) {
                const std::string_view sv = toks[ti];
                const std::string s(sv);
                const unsigned kind = char_kind(static_cast<std::uint8_t>(sv[0]));
                const std::size_t ctx = ((h_alpha * 131u) ^ (h_punct * 17u) ^ (prev_kind * 43u) ^ (ti < 4u ? (ti * 64u) : 256u)) & (kCtxSlots - 1u);

                int intra_hit = -1;
                if (s.size() >= 3u && kind != 0u) {
                    for (std::size_t ii = 0; ii < intra.size(); ++ii) {
                        if (intra[ii] == s) { intra_hit = static_cast<int>(ii); break; }
                    }
                }

                std::int64_t nval = 0;
                const bool is_int = (kind == 2u) && parse_int15(sv, nval);
                const bool is_canon = is_int && (sv.size() == 1u || sv[0] != '0') && (std::to_string(nval) == sv);

                if (ctx_has_str[ctx] && ctx_str[ctx] == s) {
                    ops.push_back(0u);
                } else if (intra_hit >= 0) {
                    ops.push_back(1u);
                    intra_refs.push_back(static_cast<std::uint8_t>(intra_hit));
                } else if (is_canon && ctx_has_num[ctx]) {
                    ops.push_back(2u);
                    detail::varint(num_deltas, zz_enc(nval - ctx_num[ctx]));
                    ctx_num[ctx] = nval;
                } else if (is_int) {
                    ops.push_back(3u);
                    num_widths.push_back(static_cast<std::uint8_t>(sv.size()));
                    detail::varint(num_deltas, zz_enc(nval - ctx_num[ctx]));
                    ctx_num[ctx] = nval;
                    ctx_has_num[ctx] = true;
                } else {
                    const auto dit = dict.idx.find(s);
                    if (dit != dict.idx.end() && s.size() >= 3u) {
                        ops.push_back(4u);
                        detail::varint(dict_refs, dit->second);
                    } else {
                        ops.push_back(5u);
                        detail::varint(lit_lens, s.size());
                        lit_bytes.insert(lit_bytes.end(), s.begin(), s.end());
                        dict.insert(s);
                    }
                }

                ctx_str[ctx] = s;
                ctx_has_str[ctx] = true;
                if (is_int) {
                    ctx_num[ctx] = nval;
                    ctx_has_num[ctx] = true;
                }
                if (s.size() >= 3u && kind != 0u && intra_hit < 0 && intra.size() < kMaxIntra) {
                    intra.push_back(s);
                }
                if (kind == 1u) h_alpha = hash_sv(sv);
                else if (kind == 0u) h_punct = hash_sv(sv);
                prev_kind = kind;
            }
            cursor = end;
        }

        Bytes combined;
        for (const Bytes* b : {&tok_counts, &ops, &intra_refs, &num_widths, &num_deltas, &dict_refs, &lit_lens, &lit_bytes}) {
            detail::varint(combined, b->size());
        }
        for (const Bytes* b : {&tok_counts, &ops, &intra_refs, &num_widths, &num_deltas, &dict_refs, &lit_lens, &lit_bytes}) {
            combined.insert(combined.end(), b->begin(), b->end());
        }
        const Bytes packed = detail::pack(combined);
        Bytes out;
        out.push_back(1u);
        detail::varint(out, combined.size());
        out.insert(out.end(), packed.begin(), packed.end());
        return out;
    }

    static Bytes decode_body(const Bytes& frame, std::size_t fp, const std::vector<std::size_t>& lengths, std::size_t expected_total) {
        const std::size_t comb_sz = detail::read_size(frame, fp);
        if (comb_sz > expected_total * 4u + 512u) detail::fail("excessive FASTA header ontology frame");
        const Bytes comb = detail::unpack(frame.data() + fp, frame.size() - fp, comb_sz);

        std::size_t cp = 0;
        std::array<std::size_t, 8> sz{};
        for (unsigned k = 0; k < 8u; ++k) sz[k] = detail::read_size(comb, cp);
        std::size_t rem = comb.size() - cp;
        std::array<std::size_t, 8> p{}, e{};
        for (unsigned k = 0; k < 8u; ++k) {
            if (sz[k] > rem) detail::fail("corrupted FASTA header sub-stream");
            p[k] = cp;
            e[k] = cp + sz[k];
            cp += sz[k];
            rem -= sz[k];
        }
        if (rem != 0u) detail::fail("trailing FASTA header sub-stream bytes");

        std::array<std::string, kCtxSlots> ctx_str{};
        std::array<bool, kCtxSlots> ctx_has_str{};
        std::array<std::int64_t, kCtxSlots> ctx_num{};
        std::array<bool, kCtxSlots> ctx_has_num{};
        RingDict dict;

        Bytes out;
        out.reserve(expected_total);
        std::int64_t prev_tc = 0;

        for (std::size_t rec_len : lengths) {
            const std::int64_t tc = prev_tc + zz_dec(detail::read_uint64(comb, p[0]));
            if (p[0] > e[0] || tc < 0 || static_cast<std::size_t>(tc) > rec_len) detail::fail("invalid FASTA token count");
            prev_tc = tc;
            const std::size_t start_out = out.size();

            std::vector<std::string> intra;
            intra.reserve(kMaxIntra);
            std::uint32_t h_alpha = 1u;
            std::uint32_t h_punct = 2u;
            unsigned prev_kind = 3u;

            for (std::size_t ti = 0; ti < static_cast<std::size_t>(tc); ++ti) {
                if (p[1] >= e[1]) detail::fail("truncated FASTA header ops");
                const unsigned op = comb[p[1]++];
                const std::size_t ctx = ((h_alpha * 131u) ^ (h_punct * 17u) ^ (prev_kind * 43u) ^ (ti < 4u ? (ti * 64u) : 256u)) & (kCtxSlots - 1u);
                std::string s;
                unsigned kind = 0u;
                std::int64_t nval = 0;
                bool is_int = false;

                if (op == 0u) {
                    if (!ctx_has_str[ctx] || ctx_str[ctx].empty()) detail::fail("uninitialized FASTA context reference");
                    s = ctx_str[ctx];
                    kind = char_kind(static_cast<std::uint8_t>(s[0]));
                    is_int = (kind == 2u) && parse_int15(s, nval);
                } else if (op == 1u) {
                    if (p[2] >= e[2]) detail::fail("truncated FASTA intra ref");
                    const unsigned ii = comb[p[2]++];
                    if (ii >= intra.size()) detail::fail("invalid FASTA intra ref");
                    s = intra[ii];
                    kind = char_kind(static_cast<std::uint8_t>(s[0]));
                    is_int = (kind == 2u) && parse_int15(s, nval);
                } else if (op == 2u || op == 3u) {
                    kind = 2u;
                    unsigned w = 0u;
                    if (op == 3u) {
                        if (p[3] >= e[3]) detail::fail("truncated FASTA num width");
                        w = comb[p[3]++];
                        if (w == 0u || w > 15u) detail::fail("invalid FASTA num width");
                    } else if (!ctx_has_num[ctx]) {
                        detail::fail("uninitialized FASTA numeric context");
                    }
                    const std::int64_t delta = zz_dec(detail::read_uint64(comb, p[4]));
                    if (p[4] > e[4]) detail::fail("truncated FASTA num delta");
                    nval = ctx_num[ctx] + delta;
                    if (nval < 0) detail::fail("negative FASTA integer");
                    s = std::to_string(nval);
                    if (op == 3u && s.size() < w) s.insert(0u, w - s.size(), '0');
                    is_int = true;
                } else if (op == 4u) {
                    const std::size_t dref = detail::read_size(comb, p[5]);
                    if (p[5] > e[5] || dref >= kDictSize || dict.words[dref].empty()) detail::fail("invalid FASTA dict ref");
                    s = dict.words[dref];
                    kind = char_kind(static_cast<std::uint8_t>(s[0]));
                    is_int = (kind == 2u) && parse_int15(s, nval);
                } else if (op == 5u) {
                    const std::size_t llen = detail::read_size(comb, p[6]);
                    if (p[6] > e[6] || llen == 0u || llen > e[7] - p[7]) detail::fail("invalid FASTA literal token");
                    s.assign(reinterpret_cast<const char*>(comb.data() + p[7]), llen);
                    p[7] += llen;
                    dict.insert(s);
                    kind = char_kind(static_cast<std::uint8_t>(s[0]));
                    is_int = (kind == 2u) && parse_int15(s, nval);
                } else {
                    detail::fail("unknown FASTA header op");
                }

                int intra_hit = -1;
                if (s.size() >= 3u && kind != 0u) {
                    for (std::size_t ii = 0; ii < intra.size(); ++ii) {
                        if (intra[ii] == s) { intra_hit = static_cast<int>(ii); break; }
                    }
                }
                ctx_str[ctx] = s;
                ctx_has_str[ctx] = true;
                if (is_int) {
                    ctx_num[ctx] = nval;
                    ctx_has_num[ctx] = true;
                }
                if (s.size() >= 3u && kind != 0u && intra_hit < 0 && intra.size() < kMaxIntra) {
                    intra.push_back(s);
                }
                if (kind == 1u) h_alpha = hash_sv(s);
                else if (kind == 0u) h_punct = hash_sv(s);
                prev_kind = kind;

                if (s.size() > expected_total - out.size()) detail::fail("FASTA header overflow");
                out.insert(out.end(), s.begin(), s.end());
            }
            if (out.size() - start_out != rec_len) detail::fail("FASTA header length mismatch");
        }
        for (unsigned k = 0; k < 8u; ++k) {
            if (p[k] != e[k]) detail::fail("unconsumed FASTA header sub-stream");
        }
        return out;
    }
};

}
