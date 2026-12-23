#include "compute/cuda_motif_scanner.hpp"
#include "compute/cpu_motif_scanner.hpp"
#include <algorithm>
#include <cuda_runtime.h>

namespace v4zip::compute {

namespace {

__device__ inline std::uint64_t slice32_cuda(const std::uint64_t* words, std::uint64_t pos) {
    const std::uint64_t idx = pos >> 5;
    const unsigned shift = static_cast<unsigned>((pos & 31ull) * 2ull);
    if (shift == 0u) return words[idx];
    return (words[idx] >> shift) | (words[idx + 1ull] << (64u - shift));
}

__device__ inline unsigned mismatch_count_32_cuda(std::uint64_t a, std::uint64_t b, unsigned valid_bases) {
    std::uint64_t diff = a ^ b;
    diff = (diff | (diff >> 1u)) & 0x5555555555555555ull;
    if (valid_bases < 32u) {
        diff &= ((1ull << (valid_bases * 2u)) - 1ull);
    }
    return static_cast<unsigned>(__popcll(diff));
}

__global__ void evaluate_v4_candidates_cuda(
    const std::uint64_t* fwd_words,
    const std::uint64_t* rev_words,
    std::uint64_t base_count,
    const AlignmentCandidate* candidates,
    AlignmentSpanResult* results,
    std::uint32_t candidate_count)
{
    const std::uint32_t gid = blockIdx.x * blockDim.x + threadIdx.x;
    if (gid >= candidate_count) return;

    const AlignmentCandidate cand = candidates[gid];
    const std::uint64_t comp_mask = (cand.v4_flags & 2u) ? 0xFFFFFFFFFFFFFFFFull : 0ull;
    const bool rev_dir = (cand.v4_flags & 1u) != 0;
    const std::uint32_t limit = cand.max_len;

    std::uint32_t offset = 0u;
    std::uint32_t total_snps = 0u;
    std::uint32_t best_len = 0u;
    std::uint32_t best_snps = 0u;
    std::int32_t best_gain = 0;

    while (offset < limit) {
        const unsigned chunk = limit - offset < 32u ? (limit - offset) : 32u;
        const std::uint64_t target_w = slice32_cuda(fwd_words, static_cast<std::uint64_t>(cand.target_pos + offset));
        const std::uint64_t source_w = rev_dir
            ? (slice32_cuda(rev_words, base_count - 1ull - static_cast<std::uint64_t>(cand.source_pos - offset)) ^ comp_mask)
            : (slice32_cuda(fwd_words, static_cast<std::uint64_t>(cand.source_pos + offset)) ^ comp_mask);

        const unsigned chunk_snps = mismatch_count_32_cuda(target_w, source_w, chunk);
        if (chunk == 32u && chunk_snps > 6u) {
            std::uint64_t diff = (target_w ^ source_w);
            diff = (diff | (diff >> 1u)) & 0x5555555555555555ull;
            unsigned local_run_snps = 0u;
            for (unsigned b = 0u; b < chunk; ++b) {
                const unsigned is_mm = static_cast<unsigned>((diff >> (b * 2u)) & 1ull);
                total_snps += is_mm;
                local_run_snps = is_mm ? (local_run_snps + 1u) : 0u;
                const std::uint32_t cur_len = offset + b + 1u;
                const std::int32_t gain = static_cast<std::int32_t>(cur_len) * 2 - static_cast<std::int32_t>(total_snps) * 11 - 38;
                if (gain > best_gain) {
                    best_gain = gain;
                    best_len = cur_len;
                    best_snps = total_snps;
                }
                if (local_run_snps >= 4u || (static_cast<std::int32_t>(cur_len) * 2 - static_cast<std::int32_t>(total_snps) * 11) < best_gain - 44) {
                    offset = limit;
                    break;
                }
            }
            break;
        }

        total_snps += chunk_snps;
        offset += chunk;
        const std::int32_t gain = static_cast<std::int32_t>(offset) * 2 - static_cast<std::int32_t>(total_snps) * 11 - 38;
        if (gain > best_gain) {
            best_gain = gain;
            best_len = offset;
            best_snps = total_snps;
        }
        if (gain < best_gain - 64) break;
    }

    if (best_len > 0u && best_len <= limit) {
        while (best_len > 0u) {
            const std::uint64_t t_idx = static_cast<std::uint64_t>(cand.target_pos + best_len - 1u);
            const std::uint64_t s_idx = rev_dir
                ? static_cast<std::uint64_t>(cand.source_pos - (best_len - 1u))
                : static_cast<std::uint64_t>(cand.source_pos + best_len - 1u);
            const unsigned tb = static_cast<unsigned>(slice32_cuda(fwd_words, t_idx) & 3ull);
            const unsigned sb = static_cast<unsigned>((slice32_cuda(fwd_words, s_idx) ^ comp_mask) & 3ull);
            if (tb == sb) break;
            --best_len;
            if (best_snps > 0u) --best_snps;
        }
        best_gain = static_cast<std::int32_t>(best_len) * 2 - static_cast<std::int32_t>(best_snps) * 11 - 38;
    }

    results[gid] = {best_len, best_snps, best_gain};
}

}

bool CudaMotifScannerAdapter::is_available() const noexcept {
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess && count > 0;
}

AcceleratorMemoryProfile CudaMotifScannerAdapter::memory_profile() const noexcept {
    if (!is_available()) return {};
    int dev = 0;
    cudaGetDevice(&dev);
    int integrated = 0;
    cudaDeviceGetAttribute(&integrated, cudaDevAttrIntegrated, dev);
    std::size_t free_bytes = 0;
    std::size_t total_bytes = 0;
    if (cudaMemGetInfo(&free_bytes, &total_bytes) != cudaSuccess) return {};
    return {
        integrated != 0 ? MemoryTopology::UnifiedHostDevice : MemoryTopology::DiscreteDeviceVram,
        static_cast<std::uint64_t>(total_bytes),
        static_cast<std::uint64_t>(free_bytes),
        static_cast<std::uint64_t>(free_bytes)
    };
}

void CudaMotifScannerAdapter::evaluate_batch(
    const PackedDnaSequence& sequence,
    const std::vector<AlignmentCandidate>& candidates,
    std::vector<AlignmentSpanResult>& results) const {
    results.resize(candidates.size());
    if (candidates.empty()) return;

    if (!is_available() || candidates.size() < 512u) {
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
        }
        return;
    }

    const auto prof = memory_profile();
    const auto& fwd = sequence.forward_words();
    const auto& rev = sequence.reverse_words();
    const std::size_t fwd_bytes = fwd.size() * sizeof(std::uint64_t);
    const std::size_t rev_bytes = rev.size() * sizeof(std::uint64_t);
    const std::uint64_t seq_bytes = fwd_bytes + rev_bytes;

    if (prof.device_available_bytes > 0 && seq_bytes + 8388608ull > (prof.device_available_bytes * 7ull) / 10ull) {
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
        }
        return;
    }

    const std::uint64_t rem_vram = prof.device_available_bytes > seq_bytes
        ? (prof.device_available_bytes - seq_bytes) / 3ull : 33554432ull;
    const std::size_t max_subbatch = std::min<std::size_t>(
        candidates.size(),
        static_cast<std::size_t>(std::max<std::uint64_t>(4096ull, std::min<std::uint64_t>(262144ull, rem_vram / 28ull))));

    std::uint64_t* d_fwd = nullptr;
    std::uint64_t* d_rev = nullptr;
    AlignmentCandidate* d_cand = nullptr;
    AlignmentSpanResult* d_res = nullptr;

    if (cudaMalloc(&d_fwd, fwd_bytes) != cudaSuccess ||
        cudaMalloc(&d_rev, rev_bytes) != cudaSuccess ||
        cudaMalloc(&d_cand, max_subbatch * sizeof(AlignmentCandidate)) != cudaSuccess ||
        cudaMalloc(&d_res, max_subbatch * sizeof(AlignmentSpanResult)) != cudaSuccess) {
        if (d_fwd) cudaFree(d_fwd);
        if (d_rev) cudaFree(d_rev);
        if (d_cand) cudaFree(d_cand);
        if (d_res) cudaFree(d_res);
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
        }
        return;
    }

    bool ok = (cudaMemcpy(d_fwd, fwd.data(), fwd_bytes, cudaMemcpyHostToDevice) == cudaSuccess) &&
              (cudaMemcpy(d_rev, rev.data(), rev_bytes, cudaMemcpyHostToDevice) == cudaSuccess);

    if (ok) {
        for (std::size_t off = 0; off < candidates.size(); off += max_subbatch) {
            const std::size_t batch_n = std::min<std::size_t>(max_subbatch, candidates.size() - off);
            const std::uint32_t n = static_cast<std::uint32_t>(batch_n);
            const dim3 block(256);
            const dim3 grid((n + block.x - 1u) / block.x);
            if (cudaMemcpy(d_cand, candidates.data() + off, batch_n * sizeof(AlignmentCandidate), cudaMemcpyHostToDevice) != cudaSuccess) {
                ok = false;
                break;
            }
            evaluate_v4_candidates_cuda<<<grid, block>>>(d_fwd, d_rev, sequence.size(), d_cand, d_res, n);
            if (cudaDeviceSynchronize() != cudaSuccess ||
                cudaMemcpy(results.data() + off, d_res, batch_n * sizeof(AlignmentSpanResult), cudaMemcpyDeviceToHost) != cudaSuccess) {
                ok = false;
                break;
            }
        }
    }

    cudaFree(d_fwd);
    cudaFree(d_rev);
    cudaFree(d_cand);
    cudaFree(d_res);

    if (!ok) {
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
        }
    }
}

}
