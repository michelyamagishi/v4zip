#pragma once
#include "v4zip/dna.hpp"
#include <array>
#include <cstddef>
#include <cstdint>

namespace v4zip::detail {

class RollingCrc32 {
    std::uint32_t state_ = 0xffffffffU;

    static const std::array<std::uint32_t, 256>& table() noexcept {
        static const auto values = [] {
            std::array<std::uint32_t, 256> t{};
            for (std::uint32_t i = 0; i < 256; ++i) {
                auto v = i;
                for (unsigned j = 0; j < 8; ++j) v = (v >> 1) ^ (0xedb88320U & (0U - (v & 1U)));
                t[i] = v;
            }
            return t;
        }();
        return values;
    }

public:
    void reset() noexcept { state_ = 0xffffffffU; }

    void update(const std::uint8_t* data, std::size_t length) noexcept {
        const auto& t = table();
        std::uint32_t s = state_;
        for (std::size_t i = 0; i < length; ++i) {
            s = t[(s ^ data[i]) & 255U] ^ (s >> 8);
        }
        state_ = s;
    }

    void update(const Bytes& bytes) noexcept {
        update(bytes.data(), bytes.size());
    }

    std::uint32_t digest() const noexcept {
        return state_ ^ 0xffffffffU;
    }
};

}
