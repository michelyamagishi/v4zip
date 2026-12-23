#pragma once
#include "compute/cpu_motif_scanner.hpp"
#include "detail/bit_ops.hpp"
#include "detail/bytes.hpp"
#include "v4zip/compute/motif_alignment.hpp"
#include "v4zip/ontology/historical_sequence_port.hpp"
#include "v4zip/ontology/sequence_ontology.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace v4zip::ontology {

struct GlobalCandidate {
    std::uint32_t target_local = 0;
    std::uint32_t max_len = 0;
    std::uint64_t source_global = 0;
    std::uint8_t v4_flags = 0;
};

inline std::uint32_t bijective_mix32(std::uint32_t x) noexcept {
    x ^= x >> 16u;
    x *= 0x7feb352du;
    x ^= x >> 15u;
    x *= 0x846ca68bu;
    x ^= x >> 16u;
    return x;
}

struct GlobalFounderSet8 {
    std::array<std::uint64_t, 8> slots{};

    void push(std::uint32_t tag11, std::uint64_t packed_anchor) noexcept {
        const std::uint64_t mask53 = (std::uint64_t{1} << 53u) - 1ull;
        const std::uint64_t entry = (static_cast<std::uint64_t>(tag11) << 53u) | (packed_anchor & mask53);
        if (slots[7] == 0ull) {
            slots[7] = entry;
            return;
        }
        for (unsigned k = 0; k < 7u; ++k) {
            if (slots[k] != 0ull && static_cast<std::uint32_t>(slots[k] >> 53u) == tag11) {
                while (k > 0u) {
                    slots[k] = slots[k - 1u];
                    --k;
                }
                slots[0] = entry;
                return;
            }
        }
        if (static_cast<std::uint32_t>(slots[7] >> 53u) == tag11 && slots[0] != 0ull) {
            slots[6] = slots[5];
            slots[5] = slots[4];
            slots[4] = slots[3];
            slots[3] = slots[2];
            slots[2] = slots[1];
            slots[1] = slots[0];
            slots[0] = entry;
            return;
        }
        for (unsigned k = 0; k < 7u; ++k) {
            if (slots[k] == 0ull) {
                while (k > 0u) {
                    slots[k] = slots[k - 1u];
                    --k;
                }
                slots[0] = entry;
                return;
            }
        }
        slots[6] = slots[5];
        slots[5] = slots[4];
        slots[4] = slots[3];
        slots[3] = slots[2];
        slots[2] = slots[1];
        slots[1] = slots[0];
        slots[0] = entry;
    }
};

class GlobalSequenceView {
    const HistoricalSequenceStorePort& hist_;
    const Bytes& page_dna_;
    const compute::PackedDnaSequence& page_packed_;
    std::uint64_t page_base_offset_ = 0;

public:
    GlobalSequenceView(
        const HistoricalSequenceStorePort& hist,
        const Bytes& page_dna,
        const compute::PackedDnaSequence& page_packed,
        std::uint64_t page_base_offset) noexcept
        : hist_(hist),
          page_dna_(page_dna),
          page_packed_(page_packed),
          page_base_offset_(page_base_offset) {}

    std::uint8_t get_base(std::uint64_t gpos) const {
        if (gpos < page_base_offset_) return hist_.get_base(gpos);
        return static_cast<std::uint8_t>(page_dna_[static_cast<std::size_t>(gpos - page_base_offset_)] & 3u);
    }

    std::uint64_t slice32_forward(std::uint64_t gpos, unsigned chunk) const {
        if (gpos >= page_base_offset_) {
            return page_packed_.slice32_forward(static_cast<std::size_t>(gpos - page_base_offset_));
        }
        if (gpos + chunk <= page_base_offset_) {
            return hist_.slice32_forward(gpos, chunk);
        }
        std::uint64_t w = 0;
        for (unsigned k = 0; k < chunk; ++k) {
            w |= (static_cast<std::uint64_t>(get_base(gpos + k)) << (k * 2u));
        }
        return w;
    }

    std::uint64_t slice32_reverse(std::uint64_t glast, unsigned chunk) const {
        if (glast < page_base_offset_) {
            return hist_.slice32_reverse(glast, chunk);
        }
        if (glast >= page_base_offset_ + (chunk - 1u)) {
            return page_packed_.slice32_reverse(static_cast<std::size_t>(glast - page_base_offset_));
        }
        std::uint64_t w = 0;
        for (unsigned k = 0; k < chunk; ++k) {
            w |= (static_cast<std::uint64_t>(get_base(glast - k)) << (k * 2u));
        }
        return w;
    }
};

inline unsigned mismatch_32bp_global(std::uint64_t a, std::uint64_t b, unsigned valid_bases) noexcept {
    std::uint64_t diff = a ^ b;
    diff = (diff | (diff >> 1u)) & 0x5555555555555555ull;
    if (valid_bases < 32u) diff &= (1ull << (valid_bases * 2u)) - 1ull;
    return detail::popcount64(diff);
}

inline bool make_global_candidate(
    std::size_t cur_local_start,
    unsigned seed_len,
    unsigned cur_transform,
    std::uint64_t anchor_packed,
    std::uint64_t page_offset,
    std::size_t page_len,
    GlobalCandidate& out) noexcept {
    if (anchor_packed == 0ull) return false;
    const std::uint64_t prev_end_global = anchor_packed >> 2u;
    if (prev_end_global < seed_len) return false;
    const std::uint64_t prev_start_global = prev_end_global - seed_len;
    const std::uint64_t cur_start_global = page_offset + cur_local_start;
    if (prev_start_global >= cur_start_global) return false;

    const unsigned prev_tr = static_cast<unsigned>(anchor_packed & 3u);
    const unsigned rel = cur_transform ^ prev_tr;
    const bool rev_dir = (rel & 1u) != 0;
    const std::uint64_t src_global = rev_dir ? (prev_end_global - 1ull) : prev_start_global;
    if (src_global >= cur_start_global) return false;

    const std::uint64_t max_target = page_len - cur_local_start;
    const std::uint64_t max_source = rev_dir
        ? (src_global + 1ull)
        : std::min<std::uint64_t>(cur_start_global - src_global, (page_offset + page_len) - src_global);
    const std::uint64_t cap = std::min<std::uint64_t>({32768ull, max_target, max_source});
    if (cap < MdlAdmissionPolicy::kMinShortLocalHomologyLength) return false;

    out.target_local = static_cast<std::uint32_t>(cur_local_start);
    out.source_global = src_global;
    out.max_len = static_cast<std::uint32_t>(cap);
    out.v4_flags = static_cast<std::uint8_t>(rel);
    return true;
}

inline void extend_global_left(
    const GlobalSequenceView& view,
    const Bytes& dna,
    std::size_t min_target_local,
    std::uint64_t page_offset,
    std::size_t page_len,
    GlobalCandidate& cand) {
    const bool rev_dir = (cand.v4_flags & 1u) != 0;
    const unsigned comp = (cand.v4_flags & 2u) ? 3u : 0u;
    while (cand.target_local > min_target_local) {
        const std::uint64_t next_tgt_global = page_offset + cand.target_local - 1ull;
        if (!rev_dir) {
            if (cand.source_global == 0ull) break;
            if (((view.get_base(cand.source_global - 1ull) ^ comp) & 3u) != (dna[cand.target_local - 1u] & 3u)) break;
            --cand.target_local;
            --cand.source_global;
        } else {
            if (cand.source_global + 1ull >= next_tgt_global) break;
            if (((view.get_base(cand.source_global + 1ull) ^ comp) & 3u) != (dna[cand.target_local - 1u] & 3u)) break;
            --cand.target_local;
            ++cand.source_global;
        }
    }
    const std::uint64_t cur_start_global = page_offset + cand.target_local;
    const std::uint64_t max_target = page_len - cand.target_local;
    const std::uint64_t max_source = rev_dir
        ? (cand.source_global + 1ull)
        : std::min<std::uint64_t>(cur_start_global - cand.source_global, (page_offset + page_len) - cand.source_global);
    cand.max_len = static_cast<std::uint32_t>(std::min<std::uint64_t>({32768ull, max_target, max_source}));
}

inline compute::AlignmentSpanResult evaluate_global_candidate(
    const GlobalSequenceView& view,
    const compute::PackedDnaSequence& page_packed,
    std::uint64_t page_offset,
    const GlobalCandidate& candidate) {
    const std::uint64_t comp_mask = (candidate.v4_flags & 2u) ? 0xFFFFFFFFFFFFFFFFull : 0ull;
    const bool rev_dir = (candidate.v4_flags & 1u) != 0;
    const std::uint32_t limit = candidate.max_len;

    if ((!rev_dir && candidate.source_global >= page_offset) ||
        (rev_dir && candidate.source_global >= page_offset + limit)) {
        compute::AlignmentCandidate local_c{
            candidate.target_local,
            static_cast<std::uint32_t>(candidate.source_global - page_offset),
            candidate.max_len, candidate.v4_flags, 0, 0, 0
        };
        return compute::evaluate_single_candidate_cpu(page_packed, local_c);
    }

    std::uint32_t offset = 0, total_snps = 0, best_len = 0, best_snps = 0;
    std::int32_t best_gain = 0;

    while (offset < limit) {
        const unsigned chunk = static_cast<unsigned>(std::min<std::uint32_t>(32u, limit - offset));
        const std::uint64_t target_w = page_packed.slice32_forward(candidate.target_local + offset);
        const std::uint64_t source_w = rev_dir
            ? (view.slice32_reverse(candidate.source_global - offset, chunk) ^ comp_mask)
            : (view.slice32_forward(candidate.source_global + offset, chunk) ^ comp_mask);

        const unsigned chunk_snps = mismatch_32bp_global(target_w, source_w, chunk);
        if (chunk == 32u && chunk_snps > 6u) {
            std::uint64_t diff = (target_w ^ source_w);
            diff = (diff | (diff >> 1u)) & 0x5555555555555555ull;
            unsigned local_run = 0;
            for (unsigned b = 0; b < chunk; ++b) {
                const unsigned is_mm = static_cast<unsigned>((diff >> (b * 2u)) & 1ull);
                total_snps += is_mm;
                local_run = is_mm ? (local_run + 1u) : 0u;
                const std::uint32_t cur_len = offset + b + 1u;
                const std::int32_t gain = static_cast<std::int32_t>(cur_len) * 2 - static_cast<std::int32_t>(total_snps) * 11 - 38;
                if (gain > best_gain) { best_gain = gain; best_len = cur_len; best_snps = total_snps; }
                if (local_run >= 4u || (static_cast<std::int32_t>(cur_len) * 2 - static_cast<std::int32_t>(total_snps) * 11) < best_gain - 44) {
                    offset = limit;
                    break;
                }
            }
            break;
        }

        total_snps += chunk_snps;
        offset += chunk;
        const std::int32_t gain = static_cast<std::int32_t>(offset) * 2 - static_cast<std::int32_t>(total_snps) * 11 - 38;
        if (gain > best_gain) { best_gain = gain; best_len = offset; best_snps = total_snps; }
        if (gain < best_gain - 64) break;
    }

    if (best_len > 0 && best_len <= limit) {
        while (best_len > 0) {
            const unsigned tb = static_cast<unsigned>(page_packed.slice32_forward(candidate.target_local + best_len - 1u) & 3ull);
            const std::uint64_t s_idx = rev_dir ? (candidate.source_global - (best_len - 1u)) : (candidate.source_global + best_len - 1u);
            const unsigned sb = static_cast<unsigned>((view.get_base(s_idx) ^ (comp_mask & 3ull)) & 3u);
            if (tb == sb) break;
            --best_len;
            if (best_snps > 0) --best_snps;
        }
        best_gain = static_cast<std::int32_t>(best_len) * 2 - static_cast<std::int32_t>(best_snps) * 11 - 38;
    }
    return {best_len, best_snps, best_gain};
}

}
