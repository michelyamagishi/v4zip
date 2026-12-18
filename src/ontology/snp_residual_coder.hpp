#pragma once
#include "detail/bytes.hpp"
#include "detail/range.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace v4zip::ontology {

class TernaryMutationModel {
    std::array<std::array<std::uint16_t, 3>, 4> counts_;

public:
    TernaryMutationModel() noexcept {
        for (auto& row : counts_) row = {8u, 4u, 4u};
    }

    std::array<std::uint32_t, 4> build_cdf(unsigned ref_base) const noexcept {
        const auto& c = counts_[ref_base & 3u];
        const std::uint64_t total = std::uint64_t(c[0]) + c[1] + c[2];
        const std::uint32_t span = detail::scale - 3u;
        const std::uint32_t c1 = 1u + static_cast<std::uint32_t>((std::uint64_t(c[0]) * span) / total);
        const std::uint32_t c2 = 2u + static_cast<std::uint32_t>(((std::uint64_t(c[0]) + c[1]) * span) / total);
        return {0u, c1, std::max(c1 + 1u, c2), detail::scale};
    }

    void observe(unsigned ref_base, unsigned mut_code) noexcept {
        auto& c = counts_[ref_base & 3u];
        if (c[mut_code] < 32000u) c[mut_code] = static_cast<std::uint16_t>(c[mut_code] + 4u);
        if (unsigned(c[0]) + c[1] + c[2] >= 2048u) {
            for (auto& v : c) v = static_cast<std::uint16_t>(std::max<unsigned>(1u, (v + 1u) >> 1));
        }
    }
};

class SnpGapStreamCodec {
public:
    static constexpr unsigned kAlphabet = 256;

    struct AdaptiveByteModel {
        std::array<std::uint16_t, kAlphabet> counts_;
        std::uint32_t total_ = kAlphabet;

        AdaptiveByteModel() noexcept { counts_.fill(1u); }

        void init_span_first() noexcept {
            for (unsigned s = 0; s < 16u; ++s) counts_[s] = 1u;
            for (unsigned s = 16u; s < kAlphabet; ++s) counts_[s] = 3u;
            total_ = 16u + (kAlphabet - 16u) * 3u;
        }

        void build_cdf(std::array<std::uint32_t, kAlphabet + 1>& cdf) const noexcept {
            cdf[0] = 0u;
            cdf[kAlphabet] = detail::scale;
            const std::uint64_t span = detail::scale - kAlphabet;
            std::uint64_t cum = 0;
            for (unsigned s = 0; s + 1u < kAlphabet; ++s) {
                cum += counts_[s];
                cdf[s + 1u] = s + 1u + static_cast<std::uint32_t>((cum * span) / total_);
            }
        }

        void observe(unsigned sym) noexcept {
            counts_[sym] = static_cast<std::uint16_t>(counts_[sym] + 8u);
            total_ += 8u;
            if (total_ >= 16384u) {
                std::uint32_t sum = 0;
                for (auto& v : counts_) {
                    v = static_cast<std::uint16_t>(std::max<unsigned>(1u, v >> 1));
                    sum += v;
                }
                total_ = sum;
            }
        }
    };

    static unsigned select_ctx(bool is_span_first, std::uint32_t prev_gap) noexcept {
        if (is_span_first) return 0u;
        if (prev_gap < 16u) return 1u;
        if (prev_gap < 64u) return 2u;
        return 3u;
    }

    static Bytes encode_gaps(const std::vector<std::uint32_t>& gaps, const std::vector<std::uint8_t>&) {
        if (gaps.empty()) return {};
        Bytes raw_varints;
        raw_varints.reserve(gaps.size() * 2u);
        for (auto g : gaps) detail::varint(raw_varints, g);
        Bytes zstd_candidate = detail::pack(raw_varints);

        detail::RangeEncoder renc;
        AdaptiveByteModel model1;
        std::array<std::uint32_t, kAlphabet + 1> cdf{};
        Bytes overflow_varints;

        for (std::size_t i = 0; i < gaps.size(); ++i) {
            const std::uint32_t g = gaps[i];
            model1.build_cdf(cdf);
            if (g < 255u) {
                renc.put(g, cdf);
                model1.observe(g);
            } else {
                renc.put(255u, cdf);
                model1.observe(255u);
                detail::varint(overflow_varints, g - 255u);
            }
        }
        const Bytes range_head = renc.finish();
        const Bytes packed_overflow = overflow_varints.empty() ? Bytes{} : detail::pack(overflow_varints);

        Bytes range_candidate;
        range_candidate.push_back(1u);
        detail::varint(range_candidate, range_head.size());
        detail::varint(range_candidate, overflow_varints.size());
        detail::varint(range_candidate, packed_overflow.size());
        range_candidate.insert(range_candidate.end(), range_head.begin(), range_head.end());
        range_candidate.insert(range_candidate.end(), packed_overflow.begin(), packed_overflow.end());

        Bytes zstd_wrapped;
        zstd_wrapped.push_back(0u);
        detail::varint(zstd_wrapped, raw_varints.size());
        zstd_wrapped.insert(zstd_wrapped.end(), zstd_candidate.begin(), zstd_candidate.end());

        return (range_candidate.size() < zstd_wrapped.size()) ? range_candidate : zstd_wrapped;
    }
};

class SnpGapStreamReader {
    std::size_t expected_count_ = 0;
    std::size_t max_dna_ = 0;
    std::size_t consumed_ = 0;
    unsigned mode_ = 0;
    Bytes raw_varints_;
    std::size_t rp_ = 0;
    Bytes head_;
    Bytes ovf_;
    std::size_t op_ = 0;
    std::unique_ptr<detail::RangeDecoder> rdec_;
    std::array<SnpGapStreamCodec::AdaptiveByteModel, 4> models_;
    std::uint32_t prev_gap_ = 64u;

public:
    SnpGapStreamReader(const Bytes& payload, std::size_t expected_count, std::size_t max_dna)
        : expected_count_(expected_count), max_dna_(max_dna) {
        if (expected_count_ == 0u) {
            if (!payload.empty()) detail::fail("unexpected non-empty SNP gap stream");
            return;
        }
        if (payload.empty()) detail::fail("missing SNP gap stream");
        std::size_t pos = 0;
        mode_ = payload[pos++];
        if (mode_ == 0u) {
            const std::size_t raw_sz = detail::read_size(payload, pos);
            if (raw_sz > expected_count_ * 5u + 16u) detail::fail("excessive SNP gap varint stream");
            raw_varints_ = detail::unpack(payload.data() + pos, payload.size() - pos, raw_sz);
            return;
        }
        if (mode_ != 1u && mode_ != 2u) detail::fail("unknown SNP gap encoding mode");
        const std::size_t head_sz = detail::read_size(payload, pos);
        const std::size_t ovf_raw_sz = detail::read_size(payload, pos);
        const std::size_t ovf_enc_sz = detail::read_size(payload, pos);
        if (head_sz > payload.size() - pos || ovf_enc_sz > payload.size() - pos - head_sz) {
            detail::fail("truncated range-coded SNP gap stream");
        }
        if (ovf_raw_sz > expected_count_ * 5u + 16u) detail::fail("excessive SNP overflow stream");
        head_.assign(payload.begin() + static_cast<std::ptrdiff_t>(pos),
                     payload.begin() + static_cast<std::ptrdiff_t>(pos + head_sz));
        pos += head_sz;
        if (ovf_raw_sz > 0u) {
            ovf_ = detail::unpack(payload.data() + pos, ovf_enc_sz, ovf_raw_sz);
        }
        if (pos + ovf_enc_sz != payload.size()) detail::fail("trailing SNP gap payload");
        if (mode_ == 2u) models_[0].init_span_first();
        rdec_ = std::make_unique<detail::RangeDecoder>(head_);
    }

    std::uint32_t next_gap(bool is_span_first) {
        if (consumed_ >= expected_count_) detail::fail("SNP gap reader overrun");
        ++consumed_;
        if (mode_ == 0u) {
            const std::size_t g = detail::read_size(raw_varints_, rp_);
            if (g > max_dna_) detail::fail("SNP gap exceeds sequence bound");
            prev_gap_ = static_cast<std::uint32_t>(g);
            return prev_gap_;
        }
        const unsigned ctx = (mode_ == 2u) ? SnpGapStreamCodec::select_ctx(is_span_first, prev_gap_) : 0u;
        std::array<std::uint32_t, SnpGapStreamCodec::kAlphabet + 1> cdf{};
        models_[ctx].build_cdf(cdf);
        const unsigned sym = rdec_->get(cdf);
        models_[ctx].observe(sym);
        std::uint32_t g = sym;
        if (sym >= 255u) {
            const std::size_t extra = detail::read_size(ovf_, op_);
            if (extra > max_dna_ - 255u) detail::fail("SNP overflow gap exceeds sequence bound");
            g = static_cast<std::uint32_t>(255u + extra);
        }
        prev_gap_ = g;
        return g;
    }

    void finish() {
        if (consumed_ != expected_count_) detail::fail("unconsumed SNP gaps");
        if (mode_ == 0u) {
            if (rp_ != raw_varints_.size()) detail::fail("trailing SNP gap varint bytes");
        } else if (expected_count_ > 0u) {
            rdec_->finish();
            if (op_ != ovf_.size()) detail::fail("trailing SNP overflow varints");
        }
    }
};

}
