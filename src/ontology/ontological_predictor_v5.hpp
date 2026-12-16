#pragma once
#include "detail/genome_profiler.hpp"
#include "detail/predictor_v3.hpp"
#include "detail/range.hpp"
#include "detail/reciprocal_lut.hpp"
#include "detail/weights.hpp"
#include "ontology/homology_experts_v5.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <vector>

namespace v4zip::ontology {

class OntologicalPredictorV5 {
    static constexpr unsigned NUM_EXPERTS = 40;
    static constexpr std::array<unsigned, 5> orbit_orders{10, 12, 15, 18, 22};

    std::vector<detail::CompactCounter> d0_, d1_, d2_, d3_, d4_, d5_, d6_, d7_, d8_, d9_;
    std::vector<detail::CompactCounter> codon2_, codon5_, codon8_, codon_wob_;
    std::vector<detail::CompactCounter> skip1_, skip2_, gapped_, run_tbl_;
    std::vector<detail::CompactCounter> prefix_tbl_;
    std::vector<std::uint16_t> rc8_, rc9_, rc10_;
    std::vector<detail::OrbitTableV3> orbits_;
    MatchModelV5 match_;
    using Weights = std::array<std::int32_t, NUM_EXPERTS>;
    Weights global_{};
    std::array<Weights, 96> local_{};
    std::array<detail::Distribution, NUM_EXPERTS> preds_{};

    detail::DnaStrategy strategy_ = detail::DnaStrategy::coding_large;
    unsigned bucket_ = 0;
    unsigned last_apm_ = 0;
    std::vector<std::array<std::uint16_t, 4>> apm_;
    std::uint64_t ctx_ = 0;
    std::size_t since_reset_ = 0;
    unsigned last_base_ = 0, run_len_ = 0;

    void update_weights(Weights& w, unsigned base, int decay, int clamp_min) noexcept {
        const auto& lt = detail::weight_tables();
        std::int32_t mx = std::numeric_limits<std::int32_t>::min();
        for (unsigned e = 0; e < NUM_EXPERTS; ++e) {
            const unsigned p = std::max(1u, std::min(65535u, preds_[e][base]));
            w[e] = (w[e] * decay) / 65536 + lt.log_probability[p];
            mx = std::max(mx, w[e]);
        }
        for (auto& v : w) v = std::max(clamp_min, v - mx);
    }

    static void eval_rc_exact(
        const std::vector<std::uint16_t>& tbl,
        std::uint64_t ctx,
        unsigned len,
        unsigned smooth,
        detail::Distribution& out) noexcept {
        const std::uint64_t m = word_mask(len);
        std::array<std::uint64_t, 4> c{};
        for (unsigned b = 0; b < 4; ++b) {
            const auto w = ((ctx << 2) | b) & m;
            const auto rc = reverse_word(w, len) ^ m;
            c[b] = (w == rc) ? tbl[w] : (std::uint64_t(tbl[w]) + tbl[rc]);
        }
        const std::uint64_t rec = detail::ReciprocalLut::instance().get(c[0] + c[1] + c[2] + c[3], smooth);
        for (unsigned b = 0; b < 4; ++b) {
            out[b] = static_cast<std::uint32_t>(((c[b] * smooth + 1) * rec) >> 32);
        }
    }

    static void obs_rc_exact(std::vector<std::uint16_t>& tbl, std::uint64_t word, unsigned len, unsigned cap) noexcept {
        const std::uint64_t w = word & word_mask(len);
        if (tbl[w] < 65000u) ++tbl[w];
        const std::uint64_t bc = w & ~std::uint64_t(3u);
        if (unsigned(tbl[bc]) + tbl[bc | 1] + tbl[bc | 2] + tbl[bc | 3] >= cap) {
            for (unsigned b = 0; b < 4; ++b) tbl[bc | b] = static_cast<std::uint16_t>((tbl[bc | b] + 1u) >> 1);
        }
    }

    static void eval_orbit(detail::OrbitTableV3& tbl, std::uint64_t ctx, unsigned smooth, detail::Distribution* out3) {
        std::array<std::array<std::uint64_t, 4>, 3> ev{};
        for (unsigned b = 0; b < 4; ++b) {
            const auto c = tbl.counts((ctx << 2) | b);
            for (unsigned k = 0; k < 3; ++k) ev[k][b] = c[k];
        }
        for (unsigned k = 0; k < 3; ++k) {
            const auto& c = ev[k];
            const std::uint64_t tot = c[0] + c[1] + c[2] + c[3];
            const std::uint64_t rec = detail::ReciprocalLut::instance().get(tot, smooth);
            for (unsigned b = 0; b < 4; ++b) {
                out3[k][b] = static_cast<std::uint32_t>(((c[b] * smooth + 1) * rec) >> 32);
            }
        }
    }

    unsigned wobble_idx() const noexcept {
        if (since_reset_ < 9) return 0u;
        const unsigned ph = static_cast<unsigned>(since_reset_ % 3u);
        const unsigned b0 = unsigned(ctx_ & 3u);
        const unsigned b1 = unsigned((ctx_ >> 2) & 3u);
        const unsigned b2 = unsigned((ctx_ >> 4) & 3u);
        const unsigned b5 = unsigned((ctx_ >> 10) & 3u);
        const unsigned b8 = unsigned((ctx_ >> 16) & 3u);
        return ph * 1024u + ((b0 << 8) | (b1 << 6) | (b2 << 4) | (b5 << 2) | b8);
    }

    unsigned prefix_idx() const noexcept {
        const unsigned pos_slot = static_cast<unsigned>(std::min<std::size_t>(15u, since_reset_));
        const unsigned prev3 = static_cast<unsigned>(ctx_ & 63u);
        return pos_slot * 64u + prev3;
    }

public:
    explicit OntologicalPredictorV5(detail::DnaStrategy strategy = detail::DnaStrategy::coding_large)
        : d0_(1), d1_(4), d2_(16), d3_(64), d4_(256), d5_(1024), d6_(4096), d7_(16384), d8_(65536), d9_(262144),
          codon2_(3 * 16), codon5_(3 * 1024), codon8_(3 * 65536), codon_wob_(3 * 1024),
          skip1_(256), skip2_(256), gapped_(1024), run_tbl_(4 * 8),
          prefix_tbl_(16 * 64),
          rc8_(1u << 16, 0), rc9_(1u << 18, 0), rc10_(1u << 20, 0),
          strategy_(strategy),
          apm_(strategy == detail::DnaStrategy::coding_large ? 3072u : 768u, {1024, 1024, 1024, 1024}) {
        orbits_.reserve(orbit_orders.size());
        orbits_.emplace_back(11, 4, 21);
        orbits_.emplace_back(13, 4, 21);
        orbits_.emplace_back(16, 4, 21);
        orbits_.emplace_back(19, 4, 21);
        orbits_.emplace_back(23, 4, 21);
    }

    void reset() noexcept {
        ctx_ = 0;
        since_reset_ = 0;
        last_base_ = 0;
        run_len_ = 0;
        match_.reset_active();
    }

    void begin_new_page() noexcept {
        reset();
        match_.clear_page_positions();
    }

    detail::Cdf predict(const Bytes& hist, std::size_t pos) {
        d0_[0].predict(preds_[0], 32);
        d1_[since_reset_ >= 1 ? (ctx_ & 3u) : 0].predict(preds_[1], 24);
        d2_[since_reset_ >= 2 ? (ctx_ & 15u) : 0].predict(preds_[2], 24);
        d3_[since_reset_ >= 3 ? (ctx_ & 63u) : 0].predict(preds_[3], 24);
        d4_[since_reset_ >= 4 ? (ctx_ & 255u) : 0].predict(preds_[4], 24);
        d5_[since_reset_ >= 5 ? (ctx_ & 1023u) : 0].predict(preds_[5], 24);
        d6_[since_reset_ >= 6 ? (ctx_ & 4095u) : 0].predict(preds_[6], 20);
        d7_[since_reset_ >= 7 ? (ctx_ & 16383u) : 0].predict(preds_[7], 16);
        d8_[since_reset_ >= 8 ? (ctx_ & 65535u) : 0].predict(preds_[8], 12);
        d9_[since_reset_ >= 9 ? (ctx_ & 262143u) : 0].predict(preds_[9], 8);

        unsigned best_ord = 0;
        for (unsigned i = 0; i < orbit_orders.size(); ++i) {
            if (since_reset_ >= orbit_orders[i]) {
                eval_orbit(orbits_[i], ctx_, 20u + i * 8u, &preds_[10 + i * 3]);
                if (preds_[10 + i * 3] != detail::Distribution{16384, 16384, 16384, 16384}) best_ord = i + 1;
            } else {
                for (unsigned k = 0; k < 3; ++k) preds_[10 + i * 3 + k] = {16384, 16384, 16384, 16384};
            }
        }
        const unsigned ph = static_cast<unsigned>(since_reset_ % 3u);
        codon2_[ph * 16u + unsigned(ctx_ & 15u)].predict(preds_[25], 24);
        codon5_[ph * 1024u + unsigned(ctx_ & 1023u)].predict(preds_[26], 20);
        codon8_[ph * 65536u + (since_reset_ >= 8 ? unsigned(ctx_ & 65535u) : 0u)].predict(preds_[27], 12);
        codon_wob_[wobble_idx()].predict(preds_[28], 16);

        const unsigned s1 = since_reset_ >= 6 ? unsigned(((ctx_ & 3u) << 6) | (((ctx_ >> 4) & 3u) << 4) | (((ctx_ >> 6) & 3u) << 2) | ((ctx_ >> 10) & 3u)) : 0u;
        const unsigned s2 = since_reset_ >= 6 ? unsigned((((ctx_ >> 2) & 3u) << 6) | (((ctx_ >> 4) & 3u) << 4) | (((ctx_ >> 8) & 3u) << 2) | ((ctx_ >> 10) & 3u)) : 0u;
        const unsigned g3 = since_reset_ >= 7 ? unsigned(((ctx_ & 15u) << 6) | (((ctx_ >> 6) & 15u) << 2) | ((ctx_ >> 12) & 3u)) : 0u;
        skip1_[s1].predict(preds_[29], 24);
        skip2_[s2].predict(preds_[30], 24);
        gapped_[g3].predict(preds_[31], 20);
        run_tbl_[last_base_ * 8u + std::min(7u, run_len_)].predict(
            preds_[32], strategy_ == detail::DnaStrategy::low_complex ? 48u : 24u);

        unsigned match_len = 0;
        const bool is_sr = (strategy_ == detail::DnaStrategy::short_reads);
        const auto mpair = match_.predict_dual(hist, pos, ctx_, since_reset_, match_len, is_sr);
        preds_[33] = mpair.first;
        preds_[34] = mpair.second;

        if (since_reset_ >= 7) eval_rc_exact(rc8_, ctx_, 8, 16, preds_[35]); else preds_[35] = {16384, 16384, 16384, 16384};
        if (since_reset_ >= 8) eval_rc_exact(rc9_, ctx_, 9, 12, preds_[36]); else preds_[36] = {16384, 16384, 16384, 16384};
        if (since_reset_ >= 9) eval_rc_exact(rc10_, ctx_, 10, 8, preds_[37]); else preds_[37] = {16384, 16384, 16384, 16384};
        preds_[38] = StemLoopHairpinExpert::predict(hist, pos, since_reset_);
        if (since_reset_ < 16u) prefix_tbl_[prefix_idx()].predict(preds_[39], 20);
        else preds_[39] = {16384, 16384, 16384, 16384};

        const unsigned match_bin = match_len == 0 ? 0u : (match_len < 24u ? 1u : 2u);
        bucket_ = ((best_ord * 3u + match_bin) * 3u + ph) % 96u;

        const auto& lt = detail::weight_tables();
        std::array<std::int64_t, 4> log_mix{};
        std::array<std::uint64_t, 4> lin_mix{};
        std::uint64_t lsum = 0;
        for (unsigned e = 0; e < NUM_EXPERTS; ++e) {
            if (e > 0 && preds_[e][0] == 16384u && preds_[e][1] == 16384u && preds_[e][2] == 16384u) continue;
            const std::uint32_t wg = lt.weight[static_cast<std::size_t>(-global_[e])];
            const std::uint32_t wl = lt.weight[static_cast<std::size_t>(-local_[bucket_][e])];
            const std::uint64_t w = (std::uint64_t(wg) + std::uint64_t(wl) * 2u) >> 10;
            lsum += w;
            for (unsigned b = 0; b < 4; ++b) {
                const unsigned p = std::max(1u, std::min(65535u, preds_[e][b]));
                log_mix[b] += std::int64_t(w) * std::int64_t(lt.log_probability[p]);
                lin_mix[b] += w * std::uint64_t(p);
            }
        }

        const std::int64_t safe_lsum = static_cast<std::int64_t>(std::max<std::uint64_t>(1, lsum));
        std::array<std::int32_t, 4> avg_log{};
        std::int32_t max_log = std::numeric_limits<std::int32_t>::min();
        for (unsigned b = 0; b < 4; ++b) {
            avg_log[b] = static_cast<std::int32_t>(log_mix[b] / safe_lsum);
            max_log = std::max(max_log, avg_log[b]);
        }
        std::array<std::uint64_t, 4> mixed{};
        std::uint64_t sum = 0;
        unsigned top = 0;
        for (unsigned b = 0; b < 4; ++b) {
            const std::int32_t diff = std::min<std::int32_t>(8192, max_log - avg_log[b]);
            const std::uint64_t geo = lt.weight[static_cast<std::size_t>(diff)] >> 8;
            const std::uint64_t lin = lin_mix[b] / static_cast<std::uint64_t>(safe_lsum);
            mixed[b] = geo * 4u + lin;
            if (mixed[b] > mixed[top]) top = b;
            sum += mixed[b];
        }
        const unsigned top_p = static_cast<unsigned>(std::min<std::uint64_t>(15u, (mixed[top] * 16u) / std::max<std::uint64_t>(1, sum)));
        const unsigned apm_ctx_base = (strategy_ == detail::DnaStrategy::coding_large && since_reset_ >= 2) ? unsigned(ctx_ & 15u) : last_base_;
        last_apm_ = (((apm_ctx_base * 3u + ph) * 4u + top) * 16u + top_p) % static_cast<unsigned>(apm_.size());
        sum = 0;
        for (unsigned b = 0; b < 4; ++b) {
            mixed[b] = std::max<std::uint64_t>(1u, (mixed[b] * apm_[last_apm_][b]) >> 10);
            sum += mixed[b];
        }
        detail::Cdf cdf{0, 0, 0, 0, detail::scale};
        std::uint64_t cum = 0;
        for (unsigned b = 0; b < 3; ++b) {
            cum += mixed[b];
            cdf[b + 1] = b + 1 + static_cast<std::uint32_t>(cum * (detail::scale - 4) / std::max<std::uint64_t>(1, sum));
        }
        return cdf;
    }

    void observe(unsigned base, std::size_t) {
        const int ldecay = (strategy_ == detail::DnaStrategy::short_reads || strategy_ == detail::DnaStrategy::low_complex) ? 64200 : 64800;
        update_weights(global_, base, 65280, -8192);
        update_weights(local_[bucket_], base, ldecay, -8192);
        auto& ac = apm_[last_apm_];
        for (unsigned b = 0; b < 4; ++b) {
            const int target = (b == base) ? 1536 : 853;
            ac[b] = static_cast<std::uint16_t>(std::clamp(int(ac[b]) + ((target - int(ac[b])) >> 6), 512, 2048));
        }
        match_.observe(base);

        d0_[0].observe(base, 512);
        if (since_reset_ >= 1) d1_[ctx_ & 3u].observe(base, 256);
        if (since_reset_ >= 2) d2_[ctx_ & 15u].observe(base, 256);
        if (since_reset_ >= 3) d3_[ctx_ & 63u].observe(base, 256);
        if (since_reset_ >= 4) d4_[ctx_ & 255u].observe(base, 192);
        if (since_reset_ >= 5) d5_[ctx_ & 1023u].observe(base, 128);
        if (since_reset_ >= 6) d6_[ctx_ & 4095u].observe(base, 128);
        if (since_reset_ >= 7) d7_[ctx_ & 16383u].observe(base, 96);
        if (since_reset_ >= 8) d8_[ctx_ & 65535u].observe(base, 96);
        if (since_reset_ >= 9) d9_[ctx_ & 262143u].observe(base, 64);

        const unsigned ph = static_cast<unsigned>(since_reset_ % 3u);
        codon2_[ph * 16u + unsigned(ctx_ & 15u)].observe(base, 192);
        codon5_[ph * 1024u + unsigned(ctx_ & 1023u)].observe(base, 128);
        if (since_reset_ >= 8) codon8_[ph * 65536u + unsigned(ctx_ & 65535u)].observe(base, 96);
        if (since_reset_ >= 9) codon_wob_[wobble_idx()].observe(base, 128);

        if (since_reset_ >= 6) {
            const unsigned s1 = unsigned(((ctx_ & 3u) << 6) | (((ctx_ >> 4) & 3u) << 4) | (((ctx_ >> 6) & 3u) << 2) | ((ctx_ >> 10) & 3u));
            const unsigned s2 = unsigned((((ctx_ >> 2) & 3u) << 6) | (((ctx_ >> 4) & 3u) << 4) | (((ctx_ >> 8) & 3u) << 2) | ((ctx_ >> 10) & 3u));
            skip1_[s1].observe(base, 128);
            skip2_[s2].observe(base, 128);
        }
        if (since_reset_ >= 7) {
            const unsigned g3 = unsigned(((ctx_ & 15u) << 6) | (((ctx_ >> 6) & 15u) << 2) | ((ctx_ >> 12) & 3u));
            gapped_[g3].observe(base, 128);
        }
        run_tbl_[last_base_ * 8u + std::min(7u, run_len_)].observe(base, 128);
        if (since_reset_ < 16u) prefix_tbl_[prefix_idx()].observe(base, 192);

        if (since_reset_ > 0 && base == last_base_) ++run_len_;
        else { last_base_ = base; run_len_ = 1; }

        const std::uint64_t word = (ctx_ << 2) | base;
        if (since_reset_ >= 7) obs_rc_exact(rc8_, word, 8, 96);
        if (since_reset_ >= 8) obs_rc_exact(rc9_, word, 9, 96);
        if (since_reset_ >= 9) obs_rc_exact(rc10_, word, 10, 64);
        for (unsigned i = 0; i < orbit_orders.size(); ++i) {
            if (since_reset_ >= orbit_orders[i]) orbits_[i].observe(word);
        }
        ctx_ = word & word_mask(24);
        ++since_reset_;
    }
};

}
