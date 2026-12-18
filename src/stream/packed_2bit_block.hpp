#pragma once

#include "detail/bytes.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>

namespace v4zip::stream {

inline constexpr std::uint8_t kStreamOptimizedStrategyTag = 6u;
inline constexpr std::size_t kDefaultStreamSubBlockBases = 131072u;
inline constexpr std::size_t kMinStreamSubBlockBases = 4096u;
inline constexpr std::size_t kMaxStreamSubBlockBases = 1048576u;

struct FounderAnchorQueryHit {
    std::uint64_t end_global = 0;
    unsigned transform = 0;
};

using FounderAnchorLookupFn = std::function<std::size_t(
    std::uint32_t canonical_w16,
    std::array<FounderAnchorQueryHit, 4>& out_hits)>;

inline const std::array<std::array<std::uint8_t, 4>, 256>& quad_unpack_lut() noexcept {
    static const auto lut = [] {
        std::array<std::array<std::uint8_t, 4>, 256> t{};
        for (std::size_t b = 0; b < 256u; ++b) {
            t[b][0] = static_cast<std::uint8_t>(b & 3u);
            t[b][1] = static_cast<std::uint8_t>((b >> 2u) & 3u);
            t[b][2] = static_cast<std::uint8_t>((b >> 4u) & 3u);
            t[b][3] = static_cast<std::uint8_t>((b >> 6u) & 3u);
        }
        return t;
    }();
    return lut;
}

inline Bytes pack_2bit_bases(const std::uint8_t* bases, std::size_t count) {
    const std::size_t packed_len = (count + 3u) >> 2u;
    Bytes out(packed_len, 0u);
    const std::size_t full_quads = count >> 2u;
    for (std::size_t q = 0; q < full_quads; ++q) {
        const std::size_t p = q << 2u;
        out[q] = static_cast<std::uint8_t>(
            (bases[p] & 3u) |
            ((bases[p + 1u] & 3u) << 2u) |
            ((bases[p + 2u] & 3u) << 4u) |
            ((bases[p + 3u] & 3u) << 6u));
    }
    const std::size_t rem_start = full_quads << 2u;
    if (rem_start < count) {
        std::uint8_t tail = 0u;
        for (std::size_t r = 0; rem_start + r < count; ++r) {
            tail |= static_cast<std::uint8_t>((bases[rem_start + r] & 3u) << (r * 2u));
        }
        out[full_quads] = tail;
    }
    return out;
}

inline void unpack_2bit_bases(
    const std::uint8_t* packed,
    std::size_t packed_len,
    std::uint8_t* dst,
    std::size_t count) {
    const std::size_t expected_packed = (count + 3u) >> 2u;
    if (packed_len != expected_packed) {
        detail::fail("invalid stream-optimized 2-bit sub-block size");
    }
    if (count == 0u) return;
    const unsigned tail_bases = static_cast<unsigned>(count & 3u);
    if (tail_bases != 0u && (packed[packed_len - 1u] >> (tail_bases * 2u)) != 0u) {
        detail::fail("nonzero stream-optimized 2-bit padding");
    }
    const auto& lut = quad_unpack_lut();
    const std::size_t full_quads = count >> 2u;
    for (std::size_t q = 0; q < full_quads; ++q) {
        std::memcpy(dst + (q << 2u), lut[packed[q]].data(), 4u);
    }
    if (tail_bases != 0u) {
        const auto& last_quad = lut[packed[full_quads]];
        const std::size_t base_off = full_quads << 2u;
        for (unsigned r = 0; r < tail_bases; ++r) {
            dst[base_off + r] = last_quad[r];
        }
    }
}

inline void unpack_word32_bases(std::uint64_t word, unsigned count, std::uint8_t* dst) noexcept {
    const auto& lut = quad_unpack_lut();
    unsigned pos = 0u;
    while (pos + 4u <= count) {
        const std::uint8_t byte = static_cast<std::uint8_t>(word & 0xFFull);
        std::memcpy(dst + pos, lut[byte].data(), 4u);
        word >>= 8u;
        pos += 4u;
    }
    while (pos < count) {
        dst[pos++] = static_cast<std::uint8_t>(word & 3ull);
        word >>= 2u;
    }
}

}
