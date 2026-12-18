#pragma once

#include "v4zip/ontology/historical_sequence_port.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace v4zip::ontology {

class DecodedFounderStore final : public HistoricalSequenceStorePort {
    std::vector<std::uint64_t> words_;
    std::uint64_t total_bases_ = 0;
    bool frozen_ = false;

    static std::uint64_t reverse_32_dibits(std::uint64_t w) noexcept {
        std::uint64_t x = ((w >> 2u) & 0x3333333333333333ull) | ((w & 0x3333333333333333ull) << 2u);
        x = ((x >> 4u) & 0x0F0F0F0F0F0F0F0Full) | ((x & 0x0F0F0F0F0F0F0F0Full) << 4u);
        x = ((x >> 8u) & 0x00FF00FF00FF00FFull) | ((x & 0x00FF00FF00FF00FFull) << 8u);
        x = ((x >> 16u) & 0x0000FFFF0000FFFFull) | ((x & 0x0000FFFF0000FFFFull) << 16u);
        return (x >> 32u) | (x << 32u);
    }

public:
    DecodedFounderStore() = default;

    DecodedFounderStore(const std::uint8_t* bases, std::size_t count, bool freeze_immediately = true) {
        reserve_bases(count);
        append_bases(bases, count);
        if (freeze_immediately) {
            freeze();
        }
    }

    void reserve_bases(std::size_t expected_bases) {
        if (!frozen_) {
            words_.reserve((expected_bases + 31u) >> 5u);
        }
    }

    void freeze() noexcept {
        frozen_ = true;
    }

    bool is_frozen() const noexcept {
        return frozen_;
    }

    std::size_t packed_memory_bytes() const noexcept {
        return words_.size() * sizeof(std::uint64_t);
    }

    std::uint64_t total_bases() const noexcept override {
        return total_bases_;
    }

    void append_bases(const std::uint8_t* bases, std::size_t count) override {
        if (frozen_ || count == 0u || bases == nullptr) {
            return;
        }
        const std::uint64_t new_total = total_bases_ + static_cast<std::uint64_t>(count);
        const std::size_t need_words = static_cast<std::size_t>((new_total + 31ull) >> 5u);
        if (words_.size() < need_words) {
            words_.resize(need_words, 0ull);
        }

        std::size_t idx = 0;
        while (idx < count && ((total_bases_ + idx) & 31ull) != 0ull) {
            const std::uint64_t pos = total_bases_ + static_cast<std::uint64_t>(idx);
            words_[static_cast<std::size_t>(pos >> 5u)] |=
                (static_cast<std::uint64_t>(bases[idx] & 3u) << ((pos & 31ull) * 2ull));
            ++idx;
        }

        std::size_t w_idx = static_cast<std::size_t>((total_bases_ + idx) >> 5u);
        while (idx + 32u <= count) {
            std::uint64_t w = 0ull;
            for (unsigned k = 0; k < 32u; ++k) {
                w |= (static_cast<std::uint64_t>(bases[idx + k] & 3u) << (k * 2u));
            }
            words_[w_idx++] = w;
            idx += 32u;
        }

        while (idx < count) {
            const std::uint64_t pos = total_bases_ + static_cast<std::uint64_t>(idx);
            words_[static_cast<std::size_t>(pos >> 5u)] |=
                (static_cast<std::uint64_t>(bases[idx] & 3u) << ((pos & 31ull) * 2ull));
            ++idx;
        }
        total_bases_ = new_total;
    }

    std::uint8_t get_base(std::uint64_t global_pos) const override {
        if (global_pos >= total_bases_) {
            throw std::runtime_error("decoded founder store base index out of range");
        }
        const std::size_t w_idx = static_cast<std::size_t>(global_pos >> 5u);
        const unsigned shift = static_cast<unsigned>((global_pos & 31ull) * 2ull);
        return static_cast<std::uint8_t>((words_[w_idx] >> shift) & 3u);
    }

    std::uint64_t slice32_forward(std::uint64_t global_pos, unsigned valid_bases) const override {
        if (valid_bases == 0u) {
            return 0ull;
        }
        const unsigned count = std::min<unsigned>(32u, valid_bases);
        if (global_pos >= total_bases_ || count > total_bases_ - global_pos) {
            throw std::runtime_error("decoded founder store forward slice out of range");
        }
        const std::size_t w_idx = static_cast<std::size_t>(global_pos >> 5u);
        const unsigned bit_off = static_cast<unsigned>((global_pos & 31ull) * 2ull);
        std::uint64_t out = words_[w_idx] >> bit_off;
        if (bit_off != 0u && w_idx + 1u < words_.size()) {
            out |= (words_[w_idx + 1u] << (64u - bit_off));
        }
        if (count < 32u) {
            out &= (std::uint64_t{1} << (count * 2u)) - 1ull;
        }
        return out;
    }

    std::uint64_t slice32_reverse(std::uint64_t global_last_pos, unsigned valid_bases) const override {
        if (valid_bases == 0u) {
            return 0ull;
        }
        const unsigned count = std::min<unsigned>(32u, valid_bases);
        if (global_last_pos >= total_bases_ || global_last_pos + 1ull < count) {
            throw std::runtime_error("decoded founder store reverse slice out of range");
        }
        if (count == 32u) {
            return reverse_32_dibits(slice32_forward(global_last_pos - 31ull, 32u));
        }
        std::uint64_t word = 0ull;
        for (unsigned k = 0; k < count; ++k) {
            word |= (static_cast<std::uint64_t>(get_base(global_last_pos - k)) << (k * 2u));
        }
        return word;
    }
};

}
