#pragma once
#include <array>
#include <cstdint>

namespace v4zip::detail {

class ReciprocalLut {
    static constexpr unsigned kMaxTotal = 513;
    static constexpr unsigned kMaxSmooth = 64;
    std::array<std::array<std::uint64_t, kMaxTotal>, kMaxSmooth> table_{};

    ReciprocalLut() noexcept {
        for (unsigned s = 1; s < kMaxSmooth; ++s) {
            for (unsigned t = 0; t < kMaxTotal; ++t) {
                table_[s][t] = (UINT64_C(1) << 48) / (std::uint64_t(t) * s + 4u);
            }
        }
    }

public:
    static const ReciprocalLut& instance() noexcept {
        static const ReciprocalLut lut;
        return lut;
    }

    std::uint64_t get(std::uint64_t total, unsigned smooth) const noexcept {
        if (smooth < kMaxSmooth && total < kMaxTotal) {
            return table_[smooth][static_cast<unsigned>(total)];
        }
        return (UINT64_C(1) << 48) / (total * smooth + 4u);
    }
};

}
