#pragma once
#include "detail/bytes.hpp"
#include "detail/range.hpp"
#include "detail/weights.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace v4zip::fastq {

class ActiveQualityCodec {
    static constexpr unsigned kMaxAscii = 128;
    static constexpr unsigned kMaxSyms = 96;
    static constexpr unsigned kNumExperts = 14;

    struct DenseCounterRow {
        std::uint16_t total = 0;
        std::vector<std::uint16_t> c;
        explicit DenseCounterRow(unsigned k = 0) : c(k, 0u) {}
    };

    struct AssocRow {
        std::uint32_t tag = UINT32_MAX;
        std::uint16_t total = 0;
        std::array<std::uint16_t, kMaxSyms> c{};
    };

    static std::uint32_t mix32(std::uint32_t x) noexcept {
        x ^= x >> 16u;
        x *= 0x7feb352du;
        x ^= x >> 15u;
        x *= 0x846ca68bu;
        return x ^ (x >> 16u);
    }

    static void probs_from_counts(const std::uint16_t* c, std::uint16_t total, unsigned k_syms, unsigned smooth, std::uint32_t* out) noexcept {
        const std::uint64_t den = std::uint64_t(total) * smooth + k_syms;
        const std::uint64_t rec = (UINT64_C(1) << 44) / den;
        for (unsigned s = 0; s < k_syms; ++s) {
            out[s] = static_cast<std::uint32_t>(
                std::clamp<std::uint64_t>(((std::uint64_t(c[s]) * smooth + 1u) * rec) >> 28u, 1u, 65535u));
        }
    }

    static void bump_dense_row(DenseCounterRow& row, unsigned sym, unsigned k_syms, std::uint16_t cap) noexcept {
        if (row.c[sym] < 60000u) {
            ++row.c[sym];
            ++row.total;
        }
        if (row.total >= cap) {
            std::uint16_t t = 0;
            for (unsigned s = 0; s < k_syms; ++s) {
                row.c[s] = static_cast<std::uint16_t>(row.c[s] >> 1u);
                t = static_cast<std::uint16_t>(t + row.c[s]);
            }
            row.total = t;
        }
    }

    static const AssocRow* find_assoc4(const std::vector<AssocRow>& tbl, std::uint32_t tag) noexcept {
        const std::size_t base = (mix32(tag) & ((tbl.size() >> 2u) - 1u)) << 2u;
        for (unsigned w = 0; w < 4u; ++w) {
            if (tbl[base + w].tag == tag) return &tbl[base + w];
        }
        return nullptr;
    }

    static void bump_assoc4(std::vector<AssocRow>& tbl, std::uint32_t tag, unsigned sym, unsigned k_syms, std::uint16_t cap) noexcept {
        const std::size_t base = (mix32(tag) & ((tbl.size() >> 2u) - 1u)) << 2u;
        std::size_t slot = SIZE_MAX;
        std::size_t min_slot = base;
        for (unsigned w = 0; w < 4u; ++w) {
            if (tbl[base + w].tag == tag) { slot = base + w; break; }
            if (tbl[base + w].total < tbl[min_slot].total) min_slot = base + w;
        }
        if (slot == SIZE_MAX) {
            if (tbl[min_slot].total > 4u) {
                std::uint16_t t = 0;
                for (unsigned s = 0; s < k_syms; ++s) {
                    tbl[min_slot].c[s] = static_cast<std::uint16_t>(tbl[min_slot].c[s] >> 1u);
                    t = static_cast<std::uint16_t>(t + tbl[min_slot].c[s]);
                }
                tbl[min_slot].total = t;
                return;
            }
            slot = min_slot;
            tbl[slot].tag = tag;
            tbl[slot].total = 0;
            std::fill_n(tbl[slot].c.begin(), k_syms, std::uint16_t{0});
        }
        auto& row = tbl[slot];
        if (row.c[sym] < 60000u) {
            ++row.c[sym];
            ++row.total;
        }
        if (row.total >= cap) {
            std::uint16_t t = 0;
            for (unsigned s = 0; s < k_syms; ++s) {
                row.c[s] = static_cast<std::uint16_t>(row.c[s] >> 1u);
                t = static_cast<std::uint16_t>(t + row.c[s]);
            }
            row.total = t;
        }
    }

    class Engine {
        unsigned k_;
        bool use_dense_o3_;
        DenseCounterRow o0_;
        std::vector<DenseCounterRow> o1_;
        std::vector<DenseCounterRow> o2_;
        std::vector<DenseCounterRow> dense_o3_;
        std::vector<AssocRow> assoc_o3_;
        std::vector<AssocRow> o4_;
        std::vector<DenseCounterRow> pos_p1_;
        std::vector<AssocRow> pos_p12_;
        std::vector<DenseCounterRow> run_p1_;
        std::vector<DenseCounterRow> mean_pos_;
        std::vector<DenseCounterRow> ambig_pos_;
        std::vector<DenseCounterRow> pos_o0_;
        std::vector<DenseCounterRow> slope_pos_;
        std::vector<DenseCounterRow> minq_pos_;
        std::vector<DenseCounterRow> dna_qual_;

        std::array<std::int32_t, kNumExperts> gw_{};
        std::array<std::array<std::int32_t, kNumExperts>, 64> lw_{};
        std::array<std::array<std::uint32_t, kMaxSyms>, kNumExperts> ep_{};
        std::vector<std::uint16_t> apm_top_, apm_sec_;
        unsigned bucket_ = 0, last_apm_idx_ = 0, last_sec_idx_ = 0, last_top_sym_ = 0, last_sec_sym_ = 0;

    public:
        explicit Engine(unsigned k_syms)
            : k_(k_syms), use_dense_o3_(k_syms <= 48u), o0_(k_syms),
              o1_(k_syms, DenseCounterRow(k_syms)), o2_(k_syms * k_syms, DenseCounterRow(k_syms)),
              dense_o3_(use_dense_o3_ ? (std::size_t(k_syms) * k_syms * k_syms) : 0u, DenseCounterRow(k_syms)),
              assoc_o3_(use_dense_o3_ ? 0u : 131072u), o4_(131072u),
              pos_p1_(256 * k_syms, DenseCounterRow(k_syms)), pos_p12_(131072u),
              run_p1_(16 * k_syms, DenseCounterRow(k_syms)), mean_pos_(32 * 64, DenseCounterRow(k_syms)),
              ambig_pos_(2 * 64, DenseCounterRow(k_syms)), pos_o0_(256, DenseCounterRow(k_syms)),
              slope_pos_(64 * 7 * k_syms, DenseCounterRow(k_syms)), minq_pos_(32 * 16 * k_syms, DenseCounterRow(k_syms)),
              dna_qual_(32 * 16 * 2 * k_syms, DenseCounterRow(k_syms)),
              apm_top_(16 * k_syms * 16, 1024u), apm_sec_(16 * k_syms * 16, 1024u) {}

        void build_cdf(
            unsigned p1, unsigned p2, unsigned p3, unsigned p4,
            unsigned pos, unsigned run_len, unsigned mean_q, unsigned min_q,
            unsigned is_ambig, bool use_dna, unsigned cur_dna, unsigned prev_dna, unsigned dna_run,
            std::array<std::uint32_t, kMaxSyms + 1>& cdf) {
            const std::uint32_t t3 = (p1 << 14u) | (p2 << 7u) | p3;
            const std::uint32_t t4 = (p1 << 21u) | (p2 << 14u) | (p3 << 7u) | p4;
            const std::uint32_t tp12 = (std::min(255u, pos) << 12u) | (std::min(63u, p1) << 6u) | std::min(63u, p2);
            const unsigned pp_idx = std::min(255u, pos) * k_ + p1;
            const unsigned run_idx = std::min(15u, run_len) * k_ + p1;
            const unsigned mean_idx = std::min(31u, mean_q >> 1u) * 64u + std::min(63u, pos >> 1u);
            const unsigned amb_idx = (is_ambig ? 64u : 0u) + std::min(63u, pos);
            const unsigned p0_idx = std::min(255u, pos);
            const unsigned slope_bin = static_cast<unsigned>(std::clamp(int(p1) - int(p2) + 3, 0, 6));
            const unsigned slope_idx = (std::min(63u, pos >> 1u) * 7u + slope_bin) * k_ + p1;
            const unsigned minq_idx = (std::min(31u, pos >> 2u) * 16u + std::min(15u, min_q >> 2u)) * k_ + p1;
            const unsigned dna_idx = ((std::min(31u, pos >> 1u) * 16u + ((cur_dna << 2u) | prev_dna)) * 2u + (dna_run >= 2u ? 1u : 0u)) * k_ + p1;
            const std::uint32_t uni = 65536u / k_;

            std::array<bool, kNumExperts> active{};
            probs_from_counts(o0_.c.data(), o0_.total, k_, 16u, ep_[0].data());
            active[0] = true;
            probs_from_counts(o1_[p1].c.data(), o1_[p1].total, k_, 24u, ep_[1].data());
            active[1] = true;

            const auto& r2 = o2_[p1 * k_ + p2];
            if (r2.total > 0) {
                probs_from_counts(r2.c.data(), r2.total, k_, 30u, ep_[2].data());
                active[2] = true;
            } else {
                std::fill_n(ep_[2].begin(), k_, uni);
            }

            if (pos >= 3u) {
                if (use_dense_o3_) {
                    const auto& r3d = dense_o3_[(std::size_t(p1) * k_ + p2) * k_ + p3];
                    if (r3d.total > 0) {
                        probs_from_counts(r3d.c.data(), r3d.total, k_, 38u, ep_[3].data());
                        active[3] = true;
                    } else {
                        std::fill_n(ep_[3].begin(), k_, uni);
                    }
                } else if (const auto* r3 = find_assoc4(assoc_o3_, t3)) {
                    probs_from_counts(r3->c.data(), r3->total, k_, 38u, ep_[3].data());
                    active[3] = true;
                } else {
                    std::fill_n(ep_[3].begin(), k_, uni);
                }
            } else {
                std::fill_n(ep_[3].begin(), k_, uni);
            }

            if (pos >= 4u) {
                if (const auto* r4 = find_assoc4(o4_, t4)) {
                    probs_from_counts(r4->c.data(), r4->total, k_, 44u, ep_[4].data());
                    active[4] = true;
                } else {
                    std::fill_n(ep_[4].begin(), k_, uni);
                }
            } else {
                std::fill_n(ep_[4].begin(), k_, uni);
            }

            probs_from_counts(pos_p1_[pp_idx].c.data(), pos_p1_[pp_idx].total, k_, 28u, ep_[5].data());
            active[5] = true;

            if (pos >= 2u) {
                if (const auto* rp = find_assoc4(pos_p12_, tp12)) {
                    probs_from_counts(rp->c.data(), rp->total, k_, 36u, ep_[6].data());
                    active[6] = true;
                } else {
                    std::fill_n(ep_[6].begin(), k_, uni);
                }
            } else {
                std::fill_n(ep_[6].begin(), k_, uni);
            }

            probs_from_counts(run_p1_[run_idx].c.data(), run_p1_[run_idx].total, k_, 24u, ep_[7].data());
            active[7] = true;
            probs_from_counts(mean_pos_[mean_idx].c.data(), mean_pos_[mean_idx].total, k_, 24u, ep_[8].data());
            active[8] = true;
            probs_from_counts(ambig_pos_[amb_idx].c.data(), ambig_pos_[ambig_idx_clamp(amb_idx)].total, k_, 20u, ep_[9].data());
            active[9] = true;
            probs_from_counts(pos_o0_[p0_idx].c.data(), pos_o0_[p0_idx].total, k_, 22u, ep_[10].data());
            active[10] = true;

            if (pos >= 2u && slope_pos_[slope_idx].total > 0) {
                probs_from_counts(slope_pos_[slope_idx].c.data(), slope_pos_[slope_idx].total, k_, 28u, ep_[11].data());
                active[11] = true;
            } else {
                std::fill_n(ep_[11].begin(), k_, uni);
            }

            if (pos >= 2u && minq_pos_[minq_idx].total > 0) {
                probs_from_counts(minq_pos_[minq_idx].c.data(), minq_pos_[minq_idx].total, k_, 26u, ep_[12].data());
                active[12] = true;
            } else {
                std::fill_n(ep_[12].begin(), k_, uni);
            }

            if (use_dna && dna_qual_[dna_idx].total > 0) {
                probs_from_counts(dna_qual_[dna_idx].c.data(), dna_qual_[dna_idx].total, k_, 24u, ep_[13].data());
                active[13] = true;
            } else {
                std::fill_n(ep_[13].begin(), k_, uni);
            }

            if (is_ambig) {
                bucket_ = 48u + std::min(15u, pos);
            } else {
                const unsigned pos_b = std::min(11u, pos >> 2u);
                const unsigned regime = (run_len >= 3u ? 2u : 0u) | (mean_q >= (k_ >> 1u) ? 1u : 0u);
                bucket_ = pos_b * 4u + regime;
            }

            const auto& lt = detail::weight_tables();
            std::array<std::int64_t, kMaxSyms> log_mix{};
            std::array<std::uint64_t, kMaxSyms> lin_mix{};
            std::uint64_t lsum = 0;

            for (unsigned e = 0; e < kNumExperts; ++e) {
                if (!active[e]) continue;
                const std::uint32_t wg = lt.weight[static_cast<std::size_t>(std::clamp(-gw_[e], 0, 8192))];
                const std::uint32_t wl = lt.weight[static_cast<std::size_t>(std::clamp(-lw_[bucket_][e], 0, 8192))];
                const std::uint64_t w = (std::uint64_t(wg) + std::uint64_t(wl) * 2u) >> 10u;
                lsum += w;
                for (unsigned s = 0; s < k_; ++s) {
                    const unsigned p = ep_[e][s];
                    log_mix[s] += std::int64_t(w) * std::int64_t(lt.log_probability[p]);
                    lin_mix[s] += w * std::uint64_t(p);
                }
            }

            const std::int64_t safe_lsum = static_cast<std::int64_t>(std::max<std::uint64_t>(1u, lsum));
            const std::uint64_t inv_lsum = (UINT64_C(1) << 32u) / static_cast<std::uint64_t>(safe_lsum);
            std::array<std::int32_t, kMaxSyms> avg_log{};
            std::int32_t max_log = std::numeric_limits<std::int32_t>::min();
            for (unsigned s = 0; s < k_; ++s) {
                avg_log[s] = static_cast<std::int32_t>(log_mix[s] / safe_lsum);
                max_log = std::max(max_log, avg_log[s]);
            }

            std::array<std::uint64_t, kMaxSyms> mixed{};
            std::uint64_t sum = 0;
            unsigned top = 0, sec = (k_ > 1u ? 1u : 0u);
            for (unsigned s = 0; s < k_; ++s) {
                const std::int32_t diff = std::min<std::int32_t>(8192, max_log - avg_log[s]);
                mixed[s] = (lt.weight[static_cast<std::size_t>(diff)] >> 8u) * 3u + ((lin_mix[s] * inv_lsum) >> 32u) + 1u;
                sum += mixed[s];
            }
            if (k_ > 1u && mixed[1] > mixed[0]) { top = 1u; sec = 0u; }
            for (unsigned s = 2u; s < k_; ++s) {
                if (mixed[s] > mixed[top]) { sec = top; top = s; }
                else if (mixed[s] > mixed[sec]) { sec = s; }
            }
            const std::uint64_t orig_sum = std::max<std::uint64_t>(1u, sum);
            last_top_sym_ = top; last_sec_sym_ = sec;
            const unsigned pbin16 = is_ambig ? 15u : std::min(14u, pos >> 2u);
            last_apm_idx_ = ((pbin16 * k_ + top) * 16u) + static_cast<unsigned>(std::min<std::uint64_t>(15u, (mixed[top] * 16u) / orig_sum));
            last_sec_idx_ = ((pbin16 * k_ + sec) * 16u) + static_cast<unsigned>(std::min<std::uint64_t>(15u, (mixed[sec] * 32u) / orig_sum));
            const std::uint64_t old_top = mixed[top];
            mixed[top] = std::max<std::uint64_t>(1u, (old_top * apm_top_[last_apm_idx_]) >> 10u);
            sum = sum - old_top + mixed[top];
            if (sec != top) {
                const std::uint64_t old_sec = mixed[sec];
                mixed[sec] = std::max<std::uint64_t>(1u, (old_sec * apm_sec_[last_sec_idx_]) >> 10u);
                sum = sum - old_sec + mixed[sec];
            }

            cdf[0] = 0u;
            cdf[k_] = detail::scale;
            std::uint64_t cum = 0;
            const std::uint64_t span = detail::scale - k_;
            for (unsigned s = 0; s + 1u < k_; ++s) {
                cum += mixed[s];
                cdf[s + 1u] = s + 1u + static_cast<std::uint32_t>((cum * span) / std::max<std::uint64_t>(1u, sum));
            }
        }

        static unsigned ambig_idx_clamp(unsigned idx) noexcept { return std::min(127u, idx); }

        void observe(
            unsigned p1, unsigned p2, unsigned p3, unsigned p4,
            unsigned pos, unsigned run_len, unsigned mean_q, unsigned min_q,
            unsigned is_ambig, bool use_dna, unsigned cur_dna, unsigned prev_dna, unsigned dna_run,
            unsigned sym) {
            const auto& lt = detail::weight_tables();
            auto upd = [&](std::array<std::int32_t, kNumExperts>& w, int decay) {
                std::int32_t mx = std::numeric_limits<std::int32_t>::min();
                for (unsigned e = 0; e < kNumExperts; ++e) {
                    w[e] = (w[e] * decay) / 65536 + lt.log_probability[ep_[e][sym]];
                    mx = std::max(mx, w[e]);
                }
                for (auto& v : w) v = std::max(-8192, v - mx);
            };
            upd(gw_, 65280);
            upd(lw_[bucket_], 64700);

            auto& apm_cell = apm_top_[last_apm_idx_];
            const int target_mult = (sym == last_top_sym_) ? 1480 : 760;
            apm_cell = static_cast<std::uint16_t>(std::clamp(int(apm_cell) + ((target_mult - int(apm_cell)) >> 5), 512, 2048));
            if (last_sec_sym_ != last_top_sym_) {
                auto& sec_cell = apm_sec_[last_sec_idx_];
                const int sec_t = (sym == last_sec_sym_) ? 1360 : 880;
                sec_cell = static_cast<std::uint16_t>(std::clamp(int(sec_cell) + ((sec_t - int(sec_cell)) >> 5), 640, 1792));
            }

            const std::uint32_t t3 = (p1 << 14u) | (p2 << 7u) | p3;
            const std::uint32_t t4 = (p1 << 21u) | (p2 << 14u) | (p3 << 7u) | p4;
            const std::uint32_t tp12 = (std::min(255u, pos) << 12u) | (std::min(63u, p1) << 6u) | std::min(63u, p2);
            const unsigned pp_idx = std::min(255u, pos) * k_ + p1;
            const unsigned run_idx = std::min(15u, run_len) * k_ + p1;
            const unsigned mean_idx = std::min(31u, mean_q >> 1u) * 64u + std::min(63u, pos >> 1u);
            const unsigned amb_idx = (is_ambig ? 64u : 0u) + std::min(63u, pos);
            const unsigned p0_idx = std::min(255u, pos);
            const unsigned slope_bin = static_cast<unsigned>(std::clamp(int(p1) - int(p2) + 3, 0, 6));
            const unsigned slope_idx = (std::min(63u, pos >> 1u) * 7u + slope_bin) * k_ + p1;
            const unsigned minq_idx = (std::min(31u, pos >> 2u) * 16u + std::min(15u, min_q >> 2u)) * k_ + p1;
            const unsigned dna_idx = ((std::min(31u, pos >> 1u) * 16u + ((cur_dna << 2u) | prev_dna)) * 2u + (dna_run >= 2u ? 1u : 0u)) * k_ + p1;

            bump_dense_row(o0_, sym, k_, 2048u);
            bump_dense_row(o1_[p1], sym, k_, 512u);
            bump_dense_row(o2_[p1 * k_ + p2], sym, k_, 512u);
            if (pos >= 3u) {
                if (use_dense_o3_) bump_dense_row(dense_o3_[(std::size_t(p1) * k_ + p2) * k_ + p3], sym, k_, 384u);
                else bump_assoc4(assoc_o3_, t3, sym, k_, 384u);
            }
            if (pos >= 4u) bump_assoc4(o4_, t4, sym, k_, 384u);
            bump_dense_row(pos_p1_[pp_idx], sym, k_, 512u);
            if (pos >= 2u) bump_assoc4(pos_p12_, tp12, sym, k_, 384u);
            bump_dense_row(run_p1_[run_idx], sym, k_, 256u);
            bump_dense_row(mean_pos_[mean_idx], sym, k_, 256u);
            bump_dense_row(ambig_pos_[amb_idx], sym, k_, 256u);
            bump_dense_row(pos_o0_[p0_idx], sym, k_, 1024u);
            if (pos >= 2u) bump_dense_row(slope_pos_[slope_idx], sym, k_, 384u);
            if (pos >= 2u) bump_dense_row(minq_pos_[minq_idx], sym, k_, 384u);
            if (use_dna) bump_dense_row(dna_qual_[dna_idx], sym, k_, 512u);
        }
    };

public:
    static Bytes encode(
        const Bytes& qual,
        const std::vector<std::size_t>& quality_boundaries,
        const std::vector<std::uint8_t>& ambig_mask,
        const Bytes& dna_bases) {
        if (qual.empty()) return {};
        std::array<std::uint8_t, 16> bitmap{};
        for (std::uint8_t c : qual) {
            if (c < 33u || c > 126u) return {};
            bitmap[c >> 3u] |= static_cast<std::uint8_t>(1u << (c & 7u));
        }

        std::array<int, kMaxAscii> char_to_rank{};
        char_to_rank.fill(-1);
        std::vector<std::uint8_t> rank_to_char;
        for (unsigned c = 33u; c <= 126u; ++c) {
            if ((bitmap[c >> 3u] >> (c & 7u)) & 1u) {
                char_to_rank[c] = static_cast<int>(rank_to_char.size());
                rank_to_char.push_back(static_cast<std::uint8_t>(c));
            }
        }
        const auto k_syms = static_cast<unsigned>(rank_to_char.size());
        if (k_syms == 0u || k_syms > kMaxSyms) return {};

        Bytes out(16);
        std::copy(bitmap.begin(), bitmap.end(), out.begin());
        if (k_syms == 1u) return out;

        Engine eng(k_syms);
        detail::RangeEncoder enc;
        std::array<std::uint32_t, kMaxSyms + 1> cdf{};
        const unsigned init_p = k_syms >> 1u;

        const bool has_amb = (ambig_mask.size() == qual.size());
        std::size_t amb_total = 0;
        if (has_amb) {
            for (auto m : ambig_mask) if (m != 0u) ++amb_total;
        }
        const bool has_dna = has_amb && (dna_bases.size() + amb_total == qual.size());
        std::size_t dna_cursor = 0;

        std::size_t b = 0;
        unsigned read_pos = 0, run_len = 0, min_q = k_syms - 1u;
        std::size_t q_sum = 0;
        unsigned p1 = init_p, p2 = init_p, p3 = init_p, p4 = init_p;
        unsigned cur_dna = 0, prev_dna = 0, dna_run = 0;
        bool prev_was_amb = true;

        for (std::size_t i = 0; i < qual.size(); ++i) {
            while (b < quality_boundaries.size() && quality_boundaries[b] == i) {
                p1 = init_p; p2 = init_p; p3 = init_p; p4 = init_p;
                read_pos = 0; run_len = 0; q_sum = 0; min_q = k_syms - 1u;
                prev_dna = 0; dna_run = 0; prev_was_amb = true;
                ++b;
            }
            const unsigned mean_q = read_pos ? static_cast<unsigned>(q_sum / read_pos) : init_p;
            const unsigned is_amb = has_amb ? unsigned(ambig_mask[i] != 0u) : 0u;
            const bool use_dna = has_dna && (is_amb == 0u);
            if (use_dna) {
                cur_dna = dna_bases[dna_cursor++] & 3u;
                dna_run = (!prev_was_amb && cur_dna == prev_dna) ? (dna_run + 1u) : 1u;
            }
            const auto s = static_cast<unsigned>(char_to_rank[qual[i]]);
            eng.build_cdf(p1, p2, p3, p4, read_pos, run_len, mean_q, min_q, is_amb, use_dna, cur_dna, prev_dna, dna_run, cdf);
            enc.put_span(s, cdf.data());
            eng.observe(p1, p2, p3, p4, read_pos, run_len, mean_q, min_q, is_amb, use_dna, cur_dna, prev_dna, dna_run, s);
            run_len = (read_pos > 0u && s == p1) ? (run_len + 1u) : 1u;
            p4 = p3; p3 = p2; p2 = p1; p1 = s;
            if (s < min_q) min_q = s;
            q_sum += s;
            if (use_dna) prev_dna = cur_dna;
            prev_was_amb = (is_amb != 0u);
            ++read_pos;
        }
        const Bytes payload = enc.finish();
        out.insert(out.end(), payload.begin(), payload.end());
        return out;
    }

    static Bytes decode(
        const Bytes& encoded,
        std::size_t expected,
        const std::vector<std::size_t>& quality_boundaries,
        const std::vector<std::uint8_t>& ambig_mask,
        const Bytes& dna_bases) {
        if (expected == 0u) {
            if (!encoded.empty()) detail::fail("unexpected bytes in empty active quality stream");
            return {};
        }
        if (encoded.size() < 16u) detail::fail("truncated active quality bitmap");

        std::vector<std::uint8_t> rank_to_char;
        for (unsigned c = 0u; c < kMaxAscii; ++c) {
            if ((encoded[c >> 3u] >> (c & 7u)) & 1u) {
                if (c < 33u || c > 126u) detail::fail("invalid Phred byte in active quality bitmap");
                rank_to_char.push_back(static_cast<std::uint8_t>(c));
            }
        }
        const auto k_syms = static_cast<unsigned>(rank_to_char.size());
        if (k_syms == 0u || k_syms > kMaxSyms) detail::fail("invalid active quality alphabet size");
        if (k_syms == 1u) {
            if (encoded.size() != 16u) detail::fail("trailing data in single-symbol quality stream");
            return Bytes(expected, rank_to_char[0]);
        }

        const Bytes body(encoded.begin() + 16, encoded.end());
        detail::RangeDecoder dec(body);
        Engine eng(k_syms);
        std::array<std::uint32_t, kMaxSyms + 1> cdf{};
        const unsigned init_p = k_syms >> 1u;

        const bool has_amb = (ambig_mask.size() == expected);
        std::size_t amb_total = 0;
        if (has_amb) {
            for (auto m : ambig_mask) if (m != 0u) ++amb_total;
        }
        const bool has_dna = has_amb && (dna_bases.size() + amb_total == expected);
        std::size_t dna_cursor = 0;

        Bytes out;
        out.reserve(expected);
        std::size_t b = 0;
        unsigned read_pos = 0, run_len = 0, min_q = k_syms - 1u;
        std::size_t q_sum = 0;
        unsigned p1 = init_p, p2 = init_p, p3 = init_p, p4 = init_p;
        unsigned cur_dna = 0, prev_dna = 0, dna_run = 0;
        bool prev_was_amb = true;

        for (std::size_t i = 0; i < expected; ++i) {
            while (b < quality_boundaries.size() && quality_boundaries[b] == i) {
                p1 = init_p; p2 = init_p; p3 = init_p; p4 = init_p;
                read_pos = 0; run_len = 0; q_sum = 0; min_q = k_syms - 1u;
                prev_dna = 0; dna_run = 0; prev_was_amb = true;
                ++b;
            }
            const unsigned mean_q = read_pos ? static_cast<unsigned>(q_sum / read_pos) : init_p;
            const unsigned is_amb = has_amb ? unsigned(ambig_mask[i] != 0u) : 0u;
            const bool use_dna = has_dna && (is_amb == 0u);
            if (use_dna) {
                cur_dna = dna_bases[dna_cursor++] & 3u;
                dna_run = (!prev_was_amb && cur_dna == prev_dna) ? (dna_run + 1u) : 1u;
            }
            eng.build_cdf(p1, p2, p3, p4, read_pos, run_len, mean_q, min_q, is_amb, use_dna, cur_dna, prev_dna, dna_run, cdf);
            const unsigned s = dec.get_span(cdf.data(), k_syms);
            if (s >= k_syms) detail::fail("decoded active quality rank out of bounds");
            out.push_back(rank_to_char[s]);
            eng.observe(p1, p2, p3, p4, read_pos, run_len, mean_q, min_q, is_amb, use_dna, cur_dna, prev_dna, dna_run, s);
            run_len = (read_pos > 0u && s == p1) ? (run_len + 1u) : 1u;
            p4 = p3; p3 = p2; p2 = p1; p1 = s;
            if (s < min_q) min_q = s;
            q_sum += s;
            if (use_dna) prev_dna = cur_dna;
            prev_was_amb = (is_amb != 0u);
            ++read_pos;
        }
        dec.finish();
        return out;
    }
};

}
