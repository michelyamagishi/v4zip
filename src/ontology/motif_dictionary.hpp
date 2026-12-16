#pragma once
#include "detail/bit_ops.hpp"
#include "detail/bytes.hpp"
#include "detail/hash.hpp"
#include "v4zip/compute/motif_alignment.hpp"
#include "v4zip/ontology/sequence_ontology.hpp"
#include "v4zip/v4.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

namespace v4zip::ontology {

class OpenCountTable16 {
    struct Slot {
        std::uint64_t key = UINT64_MAX;
        std::uint32_t count = 0;
    };
    std::vector<Slot> slots_;
    std::size_t mask_;

public:
    explicit OpenCountTable16(unsigned bits) : slots_(std::size_t{1} << bits), mask_(slots_.size() - 1u) {}

    void increment(std::uint64_t key) noexcept {
        const std::size_t idx = detail::hash_word(key) & mask_;
        for (unsigned probe = 0; probe < 8u; ++probe) {
            auto& s = slots_[(idx + probe) & mask_];
            if (s.key == key) {
                if (s.count < 0xFFFFFFFEu) ++s.count;
                return;
            }
            if (s.key == UINT64_MAX) {
                s.key = key;
                s.count = 1u;
                return;
            }
        }
    }

    std::vector<std::uint64_t> top_admitted(std::size_t max_entries) const {
        std::vector<std::pair<std::uint32_t, std::uint64_t>> candidates;
        for (const auto& s : slots_) {
            if (s.key != UINT64_MAX && MdlAdmissionPolicy::admits_motif(s.count)) {
                candidates.emplace_back(s.count, s.key);
            }
        }
        std::sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) {
            if (a.first != b.first) return a.first > b.first;
            return a.second < b.second;
        });
        const std::size_t keep = std::min(candidates.size(), max_entries);
        std::vector<std::uint64_t> dict;
        dict.reserve(keep);
        for (std::size_t i = 0; i < keep; ++i) dict.push_back(candidates[i].second);
        return dict;
    }
};

class FlatMotifLookup {
    std::array<std::uint64_t, 1024> keys_;
    std::array<std::int16_t, 1024> values_;

public:
    explicit FlatMotifLookup(const std::vector<std::uint64_t>& dict) noexcept {
        keys_.fill(UINT64_MAX);
        values_.fill(-1);
        for (std::size_t i = 0; i < dict.size(); ++i) {
            std::size_t idx = detail::hash_word(dict[i]) & 1023u;
            while (keys_[idx] != UINT64_MAX) idx = (idx + 1u) & 1023u;
            keys_[idx] = dict[i];
            values_[idx] = static_cast<std::int16_t>(i);
        }
    }

    int find(std::uint64_t canonical_kmer) const noexcept {
        std::size_t idx = detail::hash_word(canonical_kmer) & 1023u;
        while (keys_[idx] != UINT64_MAX) {
            if (keys_[idx] == canonical_kmer) return values_[idx];
            idx = (idx + 1u) & 1023u;
        }
        return -1;
    }
};

struct AnchorBucket8 {
    std::uint64_t tag = UINT64_MAX;
    std::array<std::uint64_t, 8> pos{};

    void push(std::uint64_t word, std::uint64_t entry) noexcept {
        if (tag != word) {
            tag = word;
            pos = {};
        }
        if (pos[7] == 0ull) {
            pos[7] = entry;
        }
        pos[6] = pos[5];
        pos[5] = pos[4];
        pos[4] = pos[3];
        pos[3] = pos[2];
        pos[2] = pos[1];
        pos[1] = pos[0];
        pos[0] = entry;
    }
};

inline bool make_candidate_from_anchor(
    std::size_t cur_start,
    unsigned seed_k,
    unsigned cur_transform,
    std::uint64_t packed_anchor,
    std::size_t total_n,
    compute::AlignmentCandidate& out_cand) noexcept {
    if (!packed_anchor) return false;
    const std::size_t prev_end = static_cast<std::size_t>(packed_anchor >> 2u);
    if (prev_end < seed_k) return false;
    const unsigned g = cur_transform ^ static_cast<unsigned>(packed_anchor & 3u);
    const bool rev_dir = (g & 1u) != 0;
    const unsigned comp_flag = (g & 2u);

    std::size_t src_start = 0;
    std::size_t max_len = 0;
    if (!rev_dir) {
        src_start = prev_end - seed_k;
        if (src_start >= cur_start) return false;
        max_len = std::min<std::size_t>(total_n - cur_start, cur_start - src_start);
    } else {
        src_start = prev_end - 1u;
        if (src_start >= cur_start) return false;
        max_len = std::min<std::size_t>(total_n - cur_start, src_start + 1u);
    }
    if (max_len < MdlAdmissionPolicy::kMinShortLocalHomologyLength) return false;
    if (cur_start > 0xFFFFFFFFull || src_start > 0xFFFFFFFFull) return false;

    out_cand.target_pos = static_cast<std::uint32_t>(cur_start);
    out_cand.source_pos = static_cast<std::uint32_t>(src_start);
    out_cand.max_len = static_cast<std::uint32_t>(std::min<std::size_t>(max_len, 4194304u));
    out_cand.v4_flags = static_cast<std::uint8_t>((rev_dir ? 1u : 0u) | comp_flag);
    return true;
}

inline void extend_candidate_left(
    const Bytes& dna,
    std::size_t min_target_pos,
    std::size_t total_n,
    compute::AlignmentCandidate& cand) noexcept {
    const bool rev_dir = (cand.v4_flags & 1u) != 0;
    const unsigned comp = (cand.v4_flags & 2u) ? 3u : 0u;
    std::uint32_t best_d = 0;
    std::int32_t best_gain = 0;
    unsigned snps = 0;
    for (std::uint32_t d = 1u; d <= 64u; ++d) {
        if (cand.target_pos < min_target_pos + d) break;
        if (!rev_dir) {
            if (cand.source_pos < d) break;
        } else {
            if (static_cast<std::size_t>(cand.source_pos) + d >= static_cast<std::size_t>(cand.target_pos) - d) break;
        }
        const std::size_t t_idx = cand.target_pos - d;
        const std::size_t s_idx = rev_dir ? (cand.source_pos + d) : (cand.source_pos - d);
        const bool matches = (((dna[s_idx] ^ comp) & 3u) == (dna[t_idx] & 3u));
        if (!matches) ++snps;
        if (snps > 3u) break;
        const std::int32_t gain = static_cast<std::int32_t>(d) * 2 - static_cast<std::int32_t>(snps) * 11;
        if (matches && gain > best_gain) {
            best_gain = gain;
            best_d = d;
        }
    }
    if (best_d > 0u) {
        cand.target_pos -= best_d;
        cand.source_pos = rev_dir ? (cand.source_pos + best_d) : (cand.source_pos - best_d);
        const std::size_t max_l = !rev_dir
            ? std::min<std::size_t>(total_n - cand.target_pos, cand.target_pos - cand.source_pos)
            : std::min<std::size_t>(total_n - cand.target_pos, static_cast<std::size_t>(cand.source_pos) + 1u);
        cand.max_len = static_cast<std::uint32_t>(std::min<std::size_t>(max_l, 4194304u));
    }
}

inline unsigned measure_stem_loop_hairpin(
    const compute::PackedDnaSequence& packed,
    std::size_t cur_start,
    unsigned& best_gap) noexcept {
    const std::size_t n = packed.size();
    unsigned best_stem = 0;
    best_gap = 0;
    if (cur_start < MdlAdmissionPolicy::kMinHairpinStemLength + MdlAdmissionPolicy::kMinHairpinLoopGap) {
        return 0;
    }
    const std::uint64_t fwd32 = packed.slice32_forward(cur_start);
    for (unsigned gap = MdlAdmissionPolicy::kMinHairpinLoopGap; gap <= MdlAdmissionPolicy::kMaxHairpinLoopGap; ++gap) {
        if (cur_start < gap + MdlAdmissionPolicy::kMinHairpinStemLength) break;
        const std::size_t src_last = cur_start - gap - 1u;
        const unsigned max_poss = static_cast<unsigned>(std::min<std::size_t>({32u, n - cur_start, src_last + 1u}));
        if (max_poss <= best_stem) continue;
        const std::uint64_t rc32 = packed.slice32_reverse(src_last) ^ 0xFFFFFFFFFFFFFFFFull;
        std::uint64_t diff = fwd32 ^ rc32;
        diff = (diff | (diff >> 1u)) & 0x5555555555555555ull;
        const unsigned match_len = (diff == 0ull)
            ? max_poss
            : std::min<unsigned>(max_poss, detail::ctz64(diff) >> 1u);
        if (match_len >= MdlAdmissionPolicy::kMinHairpinStemLength && match_len > best_stem) {
            best_stem = match_len;
            best_gap = gap;
        }
    }
    return best_stem;
}

}
