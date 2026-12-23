#pragma once
#include "detail/bit_ops.hpp"
#include "detail/bytes.hpp"
#include "detail/hash.hpp"
#include "detail/predictor_v3.hpp"
#include "detail/range.hpp"
#include "v4zip/v4.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <utility>
#include <vector>

namespace v4zip::ontology {

class MatchModelV5 {
    struct Slot {
        std::uint64_t tag = UINT64_MAX;
        std::array<std::uint32_t, 8> pos{};
    };
    struct ActiveTrack {
        std::size_t next = 0, recent = 0;
        int dir = 1;
        unsigned comp = 0, len = 0, err = 0, base = 0;
        std::uint32_t win = 0;
    };
    std::array<std::vector<Slot>, 4> slots_;
    std::array<ActiveTrack, 8> active_{};
    unsigned active_n_ = 0;

    static unsigned pop32(std::uint32_t w) noexcept {
        return detail::popcount32(w);
    }

public:
    MatchModelV5() {
        slots_[0].resize(std::size_t{1} << 21);
        slots_[1].resize(std::size_t{1} << 22);
        slots_[2].resize(std::size_t{1} << 22);
        slots_[3].resize(std::size_t{1} << 22);
    }

    void reset_active() noexcept { active_n_ = 0; }
    void clear_page_positions() noexcept {
        active_n_ = 0;
        for (auto& vec : slots_) std::fill(vec.begin(), vec.end(), Slot{});
    }

    std::pair<detail::Distribution, detail::Distribution> predict_dual(
        const Bytes& hist,
        std::size_t pos,
        std::uint64_t ctx,
        std::size_t since_reset,
        unsigned& out_len,
        bool is_short_reads) {
        const std::array<unsigned, 4> ks = is_short_reads
            ? std::array<unsigned, 4>{8u, 12u, 16u, 24u}
            : std::array<unsigned, 4>{10u, 12u, 16u, 24u};
        std::array<ActiveTrack, 96> choices{};
        unsigned count = 0;
        auto add = [&](ActiveTrack c) {
            if (c.next >= pos) return;
            c.base = hist[c.next] ^ c.comp;
            for (unsigned j = 0; j < count; ++j) {
                if (choices[j].next == c.next && choices[j].dir == c.dir && choices[j].comp == c.comp) {
                    if (c.len > choices[j].len) choices[j] = c;
                    return;
                }
            }
            if (count < choices.size()) choices[count++] = c;
        };

        bool keep_top = (active_n_ >= 6);
        for (unsigned i = 0; i < active_n_; ++i) {
            add(active_[i]);
            if (int(active_[i].len) - 5 * int(active_[i].err) <= 128) keep_top = false;
        }

        for (unsigned w = 0; w < 4; ++w) {
            const unsigned k = ks[w];
            if (since_reset < k) continue;
            const auto word = ctx & word_mask(k);
            const auto canon = canonical_word(word, k);
            auto& row = slots_[w][detail::hash_word(canon.word) & (slots_[w].size() - 1)];
            if (row.tag == canon.word) {
                for (auto packed : row.pos) {
                    if (keep_top) break;
                    if (!packed) continue;
                    const auto prev = static_cast<std::size_t>(packed >> 2);
                    const auto g = canon.transform ^ static_cast<unsigned>(packed & 3);
                    const auto rev = reverse_word(word, k);
                    const unsigned stab = (rev == word) ? 1u : (((rev ^ word_mask(k)) == word) ? 3u : 0u);
                    for (unsigned alt = 0; alt < (stab ? 2u : 1u); ++alt) {
                        const auto tr = g ^ (alt ? stab : 0u);
                        const bool rev_dir = (tr & 1u) != 0;
                        if (rev_dir && prev <= k) continue;
                        ActiveTrack c;
                        c.next = rev_dir ? prev - k - 1 : prev;
                        c.dir = rev_dir ? -1 : 1;
                        c.comp = (tr & 2u) ? 3u : 0u;
                        c.recent = prev;
                        if (c.next >= pos) continue;
                        if (transform_word(row.tag, k, canon.transform) != word) continue;
                        c.len = k;
                        unsigned mm = 0;
                        for (unsigned d = k + 1; d <= 512 && d <= since_reset; ++d) {
                            std::size_t src = 0;
                            if (rev_dir) {
                                if (d >= pos - c.next) break;
                                src = c.next + d;
                            } else {
                                if (d > c.next) break;
                                src = c.next - d;
                            }
                            if ((hist[src] ^ c.comp) != hist[pos - d]) {
                                ++mm;
                                if (mm > 3u) break;
                            }
                            ++c.len;
                        }
                        c.err = mm;
                        add(c);
                    }
                }
            } else {
                row.tag = canon.word;
                row.pos = {};
            }
            if (pos < (std::size_t{1} << 30)) {
                const auto entry = static_cast<std::uint32_t>((pos << 2) | canon.transform);
                if (row.pos[7] == 0u) row.pos[7] = entry;
                for (unsigned s = 6; s > 0; --s) row.pos[s] = row.pos[s - 1];
                row.pos[0] = entry;
            }
        }

        auto better = [](const ActiveTrack& a, const ActiveTrack& b) {
            const int sa = int(a.len) - 5 * int(a.err);
            const int sb = int(b.len) - 5 * int(b.err);
            if (sa != sb) return sa > sb;
            return a.recent > b.recent;
        };
        active_n_ = std::min(8u, count);
        for (unsigned i = 0; i < active_n_; ++i) {
            unsigned best = i;
            for (unsigned j = i + 1; j < count; ++j) {
                if (better(choices[j], choices[best])) best = j;
            }
            std::swap(choices[i], choices[best]);
            active_[i] = choices[i];
        }

        const detail::Distribution uni{16384, 16384, 16384, 16384};
        if (!active_n_) {
            out_len = 0;
            return {uni, uni};
        }
        out_len = active_[0].len;
        std::array<std::uint64_t, 4> votes{};
        std::uint64_t total = 0;
        for (unsigned i = 0; i < active_n_; ++i) {
            const auto& c = active_[i];
            const unsigned str = std::max(1u, c.len - std::min(c.len, 8u));
            const unsigned wt = std::max(1u, (str * str) / (1u + 5u * c.err));
            const unsigned err_total = std::min(16384u, std::max(8u, (12288u * (1u + 2u * c.err)) / (1u + str * 2u)));
            const unsigned p_match = detail::scale - err_total;
            const unsigned p_transition = (err_total * 4u) / 7u;
            const unsigned p_transversion = (err_total - p_transition) / 2u;
            for (unsigned b = 0; b < 4; ++b) {
                unsigned pb = p_transversion;
                if (b == c.base) pb = p_match;
                else if ((b ^ c.base) == 2u) pb = p_transition;
                votes[b] += std::uint64_t(wt) * pb;
            }
            total += wt;
        }
        detail::Distribution consensus{};
        for (unsigned b = 0; b < 4; ++b) {
            consensus[b] = static_cast<std::uint32_t>(std::max<std::uint64_t>(1u, votes[b] / std::max<std::uint64_t>(1u, total)));
        }

        detail::Distribution lead = uni;
        const auto& top_c = active_[0];
        if (top_c.len >= 12u) {
            const unsigned str0 = top_c.len - 8u;
            const unsigned err0 = std::min(16384u, std::max(4u, (8192u * (1u + 3u * top_c.err)) / (1u + str0 * 3u)));
            const unsigned pm = detail::scale - err0;
            const unsigned ptr = (err0 * 4u) / 7u;
            const unsigned ptv = std::max(1u, (err0 - ptr) / 2u);
            for (unsigned b = 0; b < 4; ++b) {
                if (b == top_c.base) lead[b] = pm;
                else if ((b ^ top_c.base) == 2u) lead[b] = std::max(1u, ptr);
                else lead[b] = ptv;
            }
        }
        return {consensus, lead};
    }

    void observe(unsigned base) noexcept {
        unsigned kept = 0;
        for (unsigned i = 0; i < active_n_; ++i) {
            auto c = active_[i];
            const bool mis = (base != c.base);
            c.win = (c.win << 1) | unsigned(mis);
            c.err = pop32(c.win);
            if (c.err > 5u) continue;
            if (c.dir < 0 && c.next == 0) continue;
            c.next = c.dir > 0 ? c.next + 1 : c.next - 1;
            c.len = std::min(4096u, c.len + 1);
            active_[kept++] = c;
        }
        active_n_ = kept;
    }
};

class StemLoopHairpinExpert {
public:
    static detail::Distribution predict(const Bytes& hist, std::size_t pos, std::size_t since_reset) noexcept {
        if (since_reset < 10u || pos < 10u) return {16384, 16384, 16384, 16384};
        unsigned best_stem = 0;
        unsigned pred_base = 0;
        const std::size_t max_scan = std::min<std::size_t>(since_reset, pos);
        for (unsigned span_back = 8u; span_back <= 68u && span_back + 1u < max_scan; span_back += 1u) {
            const std::size_t mirror_next = pos - span_back - 1u;
            unsigned matched = 0;
            for (unsigned d = 1u; d <= 24u; ++d) {
                if (mirror_next + d >= pos - d) break;
                if ((hist[mirror_next + d] ^ 3u) != hist[pos - d]) break;
                ++matched;
            }
            if (matched >= 6u && matched > best_stem) {
                best_stem = matched;
                pred_base = static_cast<unsigned>(hist[mirror_next] ^ 3u);
            }
        }
        if (best_stem < 6u) return {16384, 16384, 16384, 16384};
        const unsigned err_p = std::max(16u, 4096u / (best_stem - 3u));
        detail::Distribution out{err_p, err_p, err_p, err_p};
        out[pred_base] = detail::scale - 3u * err_p;
        return out;
    }
};

}
