#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>

namespace v4zip::compute {

enum class MemoryTopology : std::uint8_t {
    CpuOnly = 0,
    UnifiedHostDevice = 1,
    DiscreteDeviceVram = 2
};

struct AcceleratorMemoryProfile {
    MemoryTopology topology = MemoryTopology::CpuOnly;
    std::uint64_t device_total_bytes = 0;
    std::uint64_t device_available_bytes = 0;
    std::uint64_t max_single_buffer_bytes = 0;
};

class PackedDnaSequence {
    std::vector<std::uint64_t> forward_words_;
    std::vector<std::uint64_t> reverse_words_;
    std::size_t base_count_ = 0;

public:
    explicit PackedDnaSequence(const std::vector<std::uint8_t>& bases) : base_count_(bases.size()) {
        const std::size_t word_count = (base_count_ + 31u) / 32u + 3u;
        forward_words_.assign(word_count, 0ull);
        reverse_words_.assign(word_count, 0ull);
        for (std::size_t i = 0; i < base_count_; ++i) {
            const std::uint64_t b = static_cast<std::uint64_t>(bases[i] & 3u);
            forward_words_[i >> 5] |= (b << ((i & 31u) * 2u));
            const std::size_t ri = base_count_ - 1u - i;
            reverse_words_[ri >> 5] |= (b << ((ri & 31u) * 2u));
        }
    }

    std::size_t size() const noexcept { return base_count_; }
    const std::vector<std::uint64_t>& forward_words() const noexcept { return forward_words_; }
    const std::vector<std::uint64_t>& reverse_words() const noexcept { return reverse_words_; }

    std::uint64_t slice32_forward(std::size_t pos) const noexcept {
        const std::size_t idx = pos >> 5;
        const unsigned shift = static_cast<unsigned>((pos & 31u) * 2u);
        if (shift == 0u) return forward_words_[idx];
        return (forward_words_[idx] >> shift) | (forward_words_[idx + 1u] << (64u - shift));
    }

    std::uint64_t slice32_reverse(std::size_t rev_start_in_forward) const noexcept {
        const std::size_t rpos = base_count_ - 1u - rev_start_in_forward;
        const std::size_t idx = rpos >> 5;
        const unsigned shift = static_cast<unsigned>((rpos & 31u) * 2u);
        if (shift == 0u) return reverse_words_[idx];
        return (reverse_words_[idx] >> shift) | (reverse_words_[idx + 1u] << (64u - shift));
    }
};

struct AlignmentCandidate {
    std::uint32_t target_pos = 0;
    std::uint32_t source_pos = 0;
    std::uint32_t max_len = 0;
    std::uint8_t v4_flags = 0;
    std::uint8_t pad0 = 0;
    std::uint8_t pad1 = 0;
    std::uint8_t pad2 = 0;
};

struct AlignmentSpanResult {
    std::uint32_t aligned_len = 0;
    std::uint32_t snp_count = 0;
    std::int32_t net_bit_savings = 0;
};

static_assert(sizeof(AlignmentCandidate) == 16, "AlignmentCandidate layout mismatch");
static_assert(sizeof(AlignmentSpanResult) == 12, "AlignmentSpanResult layout mismatch");

class MotifScannerPort {
public:
    virtual ~MotifScannerPort() = default;
    virtual void evaluate_batch(
        const PackedDnaSequence& sequence,
        const std::vector<AlignmentCandidate>& candidates,
        std::vector<AlignmentSpanResult>& results) const = 0;
    virtual const char* backend_name() const noexcept = 0;
    virtual AcceleratorMemoryProfile memory_profile() const noexcept {
        return {};
    }
};

}
