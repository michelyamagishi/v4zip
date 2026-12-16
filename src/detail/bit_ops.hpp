#pragma once
#include <cstdint>
#if defined(_MSC_VER)
#include <intrin.h>
#endif

namespace v4zip::detail {

inline unsigned popcount32(std::uint32_t value) noexcept {
#if defined(_MSC_VER) && !defined(__clang__)
    std::uint32_t x = value - ((value >> 1u) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2u) & 0x33333333u);
    return (((x + (x >> 4u)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24u;
#else
    return static_cast<unsigned>(__builtin_popcount(value));
#endif
}

inline unsigned popcount64(std::uint64_t value) noexcept {
#if defined(_MSC_VER) && !defined(__clang__)
    std::uint64_t x = value - ((value >> 1ull) & 0x5555555555555555ull);
    x = (x & 0x3333333333333333ull) + ((x >> 2ull) & 0x3333333333333333ull);
    return static_cast<unsigned>((((x + (x >> 4ull)) & 0x0F0F0F0F0F0F0F0Full) * 0x0101010101010101ull) >> 56ull);
#else
    return static_cast<unsigned>(__builtin_popcountll(value));
#endif
}

inline unsigned ctz64(std::uint64_t value) noexcept {
    if (value == 0ull) return 64u;
#if defined(_MSC_VER) && !defined(__clang__)
    unsigned long index = 0;
    _BitScanForward64(&index, value);
    return static_cast<unsigned>(index);
#else
    return static_cast<unsigned>(__builtin_ctzll(value));
#endif
}

}
