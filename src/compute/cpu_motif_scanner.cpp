#include "compute/cpu_motif_scanner.hpp"
#include "detail/bit_ops.hpp"
#include <algorithm>

namespace v4zip::compute {

namespace {

inline unsigned mismatch_count_32bp(std::uint64_t a, std::uint64_t b, unsigned valid_bases) noexcept {
    std::uint64_t diff = a ^ b;
    diff = (diff | (diff >> 1u)) & 0x5555555555555555ull;
    if (valid_bases < 32u) {
        diff &= (1ull << (valid_bases * 2u)) - 1ull;
    }
    return detail::popcount64(diff);
}

}

AlignmentSpanResult evaluate_single_candidate_cpu(
    const PackedDnaSequence& sequence,
    const AlignmentCandidate& candidate) noexcept {
    const std::uint64_t comp_mask = (candidate.v4_flags & 2u) ? 0xFFFFFFFFFFFFFFFFull : 0ull;
    const bool rev_dir = (candidate.v4_flags & 1u) != 0;
    const std::uint32_t limit = candidate.max_len;

    std::uint32_t offset = 0;
    std::uint32_t total_snps = 0;
    std::uint32_t best_len = 0;
    std::uint32_t best_snps = 0;
    std::int32_t best_gain = 0;

    while (offset < limit) {
        const unsigned chunk = static_cast<unsigned>(std::min<std::uint32_t>(32u, limit - offset));
        const std::uint64_t target_w = sequence.slice32_forward(candidate.target_pos + offset);
        const std::uint64_t source_w = rev_dir
            ? (sequence.slice32_reverse(candidate.source_pos - offset) ^ comp_mask)
            : (sequence.slice32_forward(candidate.source_pos + offset) ^ comp_mask);

        const unsigned chunk_snps = mismatch_count_32bp(target_w, source_w, chunk);
        if (chunk == 32u && chunk_snps > 6u) {
            std::uint64_t diff = (target_w ^ source_w);
            diff = (diff | (diff >> 1u)) & 0x5555555555555555ull;
            unsigned local_run_snps = 0;
            for (unsigned b = 0; b < chunk; ++b) {
                const unsigned is_mm = static_cast<unsigned>((diff >> (b * 2u)) & 1ull);
                total_snps += is_mm;
                local_run_snps = is_mm ? (local_run_snps + 1u) : 0u;
                const std::uint32_t cur_len = offset + b + 1u;
                const std::int32_t gain = static_cast<std::int32_t>(cur_len) * 2
                    - static_cast<std::int32_t>(total_snps) * 11 - 38;
                if (gain > best_gain) {
                    best_gain = gain;
                    best_len = cur_len;
                    best_snps = total_snps;
                }
                if (local_run_snps >= 4u || static_cast<std::int32_t>(cur_len) * 2 - static_cast<std::int32_t>(total_snps) * 11 < best_gain - 44) {
                    offset = limit;
                    break;
                }
            }
            break;
        }

        total_snps += chunk_snps;
        offset += chunk;
        const std::int32_t gain = static_cast<std::int32_t>(offset) * 2
            - static_cast<std::int32_t>(total_snps) * 11 - 38;
        if (gain > best_gain) {
            best_gain = gain;
            best_len = offset;
            best_snps = total_snps;
        }
        if (gain < best_gain - 64) {
            break;
        }
    }

    if (best_len > 0 && best_len <= limit) {
        while (best_len > 0) {
            const std::size_t t_idx = candidate.target_pos + best_len - 1u;
            const std::size_t s_idx = rev_dir ? (candidate.source_pos - (best_len - 1u)) : (candidate.source_pos + best_len - 1u);
            const unsigned tb = static_cast<unsigned>((sequence.slice32_forward(t_idx) & 3ull));
            const unsigned sb = static_cast<unsigned>(((sequence.slice32_forward(s_idx) ^ comp_mask) & 3ull));
            if (tb == sb) break;
            --best_len;
            if (best_snps > 0) --best_snps;
        }
        best_gain = static_cast<std::int32_t>(best_len) * 2 - static_cast<std::int32_t>(best_snps) * 11 - 38;
    }

    return {best_len, best_snps, best_gain};
}

void CpuMotifScannerAdapter::evaluate_batch(
    const PackedDnaSequence& sequence,
    const std::vector<AlignmentCandidate>& candidates,
    std::vector<AlignmentSpanResult>& results) const {
    results.resize(candidates.size());
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
    }
}

}
