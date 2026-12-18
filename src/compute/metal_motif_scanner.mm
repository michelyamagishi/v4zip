#include "compute/metal_motif_scanner.hpp"
#include "compute/cpu_motif_scanner.hpp"
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <cstring>

namespace v4zip::compute {

namespace {

const char* kMetalKernelSource = R"MSL(
#include <metal_stdlib>
using namespace metal;

struct AlignmentCandidateGpu {
    uint target_pos;
    uint source_pos;
    uint max_len;
    uchar v4_flags;
    uchar pad0;
    uchar pad1;
    uchar pad2;
};

struct AlignmentSpanResultGpu {
    uint aligned_len;
    uint snp_count;
    int net_bit_savings;
};

inline ulong slice32_words(device const ulong* words, ulong pos) {
    ulong idx = pos >> 5;
    uint shift = uint((pos & 31ul) * 2ul);
    if (shift == 0u) return words[idx];
    return (words[idx] >> shift) | (words[idx + 1ul] << (64u - shift));
}

inline uint mismatch_count_32(ulong a, ulong b, uint valid_bases) {
    ulong diff = a ^ b;
    diff = (diff | (diff >> 1ul)) & 0x5555555555555555ul;
    if (valid_bases < 32u) {
        diff &= ((1ul << (valid_bases * 2u)) - 1ul);
    }
    return uint(popcount(diff));
}

kernel void evaluate_v4_candidates_metal(
    device const ulong* fwd_words [[buffer(0)]],
    device const ulong* rev_words [[buffer(1)]],
    constant ulong& base_count [[buffer(2)]],
    device const AlignmentCandidateGpu* candidates [[buffer(3)]],
    device AlignmentSpanResultGpu* results [[buffer(4)]],
    constant uint& candidate_count [[buffer(5)]],
    uint gid [[thread_position_in_grid]])
{
    if (gid >= candidate_count) return;
    AlignmentCandidateGpu cand = candidates[gid];
    ulong comp_mask = (cand.v4_flags & 2u) ? 0xFFFFFFFFFFFFFFFFul : 0ul;
    bool rev_dir = (cand.v4_flags & 1u) != 0;
    uint limit = cand.max_len;

    uint offset = 0u;
    uint total_snps = 0u;
    uint best_len = 0u;
    uint best_snps = 0u;
    int best_gain = 0;

    while (offset < limit) {
        uint chunk = min(32u, limit - offset);
        ulong target_w = slice32_words(fwd_words, ulong(cand.target_pos + offset));
        ulong source_w = rev_dir
            ? (slice32_words(rev_words, base_count - 1ul - ulong(cand.source_pos - offset)) ^ comp_mask)
            : (slice32_words(fwd_words, ulong(cand.source_pos + offset)) ^ comp_mask);

        uint chunk_snps = mismatch_count_32(target_w, source_w, chunk);
        if (chunk == 32u && chunk_snps > 6u) {
            ulong diff = (target_w ^ source_w);
            diff = (diff | (diff >> 1ul)) & 0x5555555555555555ul;
            uint local_run_snps = 0u;
            for (uint b = 0u; b < chunk; ++b) {
                uint is_mm = uint((diff >> (b * 2u)) & 1ul);
                total_snps += is_mm;
                local_run_snps = is_mm ? (local_run_snps + 1u) : 0u;
                uint cur_len = offset + b + 1u;
                int gain = int(cur_len) * 2 - int(total_snps) * 11 - 38;
                if (gain > best_gain) {
                    best_gain = gain;
                    best_len = cur_len;
                    best_snps = total_snps;
                }
                if (local_run_snps >= 4u || (int(cur_len) * 2 - int(total_snps) * 11) < best_gain - 44) {
                    offset = limit;
                    break;
                }
            }
            break;
        }

        total_snps += chunk_snps;
        offset += chunk;
        int gain = int(offset) * 2 - int(total_snps) * 11 - 38;
        if (gain > best_gain) {
            best_gain = gain;
            best_len = offset;
            best_snps = total_snps;
        }
        if (gain < best_gain - 64) break;
    }

    if (best_len > 0u && best_len <= limit) {
        while (best_len > 0u) {
            ulong t_idx = ulong(cand.target_pos + best_len - 1u);
            ulong s_idx = rev_dir ? ulong(cand.source_pos - (best_len - 1u)) : ulong(cand.source_pos + best_len - 1u);
            uint tb = uint(slice32_words(fwd_words, t_idx) & 3ul);
            uint sb = uint((slice32_words(fwd_words, s_idx) ^ comp_mask) & 3ul);
            if (tb == sb) break;
            --best_len;
            if (best_snps > 0u) --best_snps;
        }
        best_gain = int(best_len) * 2 - int(best_snps) * 11 - 38;
    }

    AlignmentSpanResultGpu out;
    out.aligned_len = best_len;
    out.snp_count = best_snps;
    out.net_bit_savings = best_gain;
    results[gid] = out;
}
)MSL";

}

struct MetalMotifScannerAdapter::Impl {
    id<MTLDevice> device = nil;
    id<MTLCommandQueue> queue = nil;
    id<MTLComputePipelineState> pipeline = nil;
    bool unified_memory = true;

    Impl() {
        @autoreleasepool {
            device = MTLCreateSystemDefaultDevice();
            if (!device) return;
            unified_memory = [device hasUnifiedMemory];
            queue = [device newCommandQueue];
            if (!queue) return;
            NSError* err = nil;
            NSString* src = [NSString stringWithUTF8String:kMetalKernelSource];
            MTLCompileOptions* opts = [[MTLCompileOptions alloc] init];
            id<MTLLibrary> lib = [device newLibraryWithSource:src options:opts error:&err];
            if (!lib) return;
            id<MTLFunction> fn = [lib newFunctionWithName:@"evaluate_v4_candidates_metal"];
            if (!fn) return;
            pipeline = [device newComputePipelineStateWithFunction:fn error:&err];
        }
    }
};

MetalMotifScannerAdapter::MetalMotifScannerAdapter()
    : impl_(std::make_shared<Impl>()) {}

bool MetalMotifScannerAdapter::is_available() const noexcept {
    return impl_ && impl_->device != nil && impl_->queue != nil && impl_->pipeline != nil;
}

const char* MetalMotifScannerAdapter::backend_name() const noexcept {
    if (is_available() && !impl_->unified_memory) return "apple-metal-discrete-gpu";
    return "apple-metal-unified-gpu";
}

AcceleratorMemoryProfile MetalMotifScannerAdapter::memory_profile() const noexcept {
    if (!is_available()) return {};
    @autoreleasepool {
        const std::uint64_t total = static_cast<std::uint64_t>([impl_->device recommendedMaxWorkingSetSize]);
        const std::uint64_t used = static_cast<std::uint64_t>([impl_->device currentAllocatedSize]);
        const std::uint64_t avail = total > used ? (total - used) : (total / 2ull);
        const std::uint64_t max_buf = static_cast<std::uint64_t>([impl_->device maxBufferLength]);
        return {
            impl_->unified_memory ? MemoryTopology::UnifiedHostDevice : MemoryTopology::DiscreteDeviceVram,
            total,
            avail,
            max_buf
        };
    }
}

void MetalMotifScannerAdapter::evaluate_batch(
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

    @autoreleasepool {
        const auto prof = memory_profile();
        const auto& fwd = sequence.forward_words();
        const auto& rev = sequence.reverse_words();
        const std::uint64_t seq_bytes = (fwd.size() + rev.size()) * sizeof(std::uint64_t);
        if (fwd.size() * sizeof(std::uint64_t) > prof.max_single_buffer_bytes ||
            (!impl_->unified_memory && seq_bytes + 8388608ull > (prof.device_available_bytes * 7ull) / 10ull)) {
            for (std::size_t i = 0; i < candidates.size(); ++i) {
                results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
            }
            return;
        }

        const std::uint64_t base_count = static_cast<std::uint64_t>(sequence.size());
        id<MTLBuffer> fwd_buf = [impl_->device newBufferWithBytes:fwd.data()
                                                           length:fwd.size() * sizeof(std::uint64_t)
                                                          options:MTLResourceStorageModeShared];
        id<MTLBuffer> rev_buf = [impl_->device newBufferWithBytes:rev.data()
                                                           length:rev.size() * sizeof(std::uint64_t)
                                                          options:MTLResourceStorageModeShared];
        if (!fwd_buf || !rev_buf) {
            for (std::size_t i = 0; i < candidates.size(); ++i) {
                results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
            }
            return;
        }

        std::size_t max_subbatch = candidates.size();
        if (!impl_->unified_memory) {
            const std::uint64_t rem = prof.device_available_bytes > seq_bytes
                ? (prof.device_available_bytes - seq_bytes) / 3ull : 16777216ull;
            max_subbatch = static_cast<std::size_t>(std::max<std::uint64_t>(4096ull, std::min<std::uint64_t>(262144ull, rem / 28ull)));
        }

        for (std::size_t off = 0; off < candidates.size(); off += max_subbatch) {
            const std::size_t batch_n = std::min<std::size_t>(max_subbatch, candidates.size() - off);
            const std::uint32_t cand_count = static_cast<std::uint32_t>(batch_n);
            id<MTLBuffer> cand_buf = [impl_->device newBufferWithBytes:candidates.data() + off
                                                                length:batch_n * sizeof(AlignmentCandidate)
                                                               options:MTLResourceStorageModeShared];
            id<MTLBuffer> res_buf = [impl_->device newBufferWithLength:batch_n * sizeof(AlignmentSpanResult)
                                                               options:MTLResourceStorageModeShared];
            if (!cand_buf || !res_buf) {
                for (std::size_t i = off; i < off + batch_n; ++i) {
                    results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
                }
                continue;
            }

            id<MTLCommandBuffer> cmd = [impl_->queue commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
            [enc setComputePipelineState:impl_->pipeline];
            [enc setBuffer:fwd_buf offset:0 atIndex:0];
            [enc setBuffer:rev_buf offset:0 atIndex:1];
            [enc setBytes:&base_count length:sizeof(base_count) atIndex:2];
            [enc setBuffer:cand_buf offset:0 atIndex:3];
            [enc setBuffer:res_buf offset:0 atIndex:4];
            [enc setBytes:&cand_count length:sizeof(cand_count) atIndex:5];

            const NSUInteger tg_width = std::min<NSUInteger>(256, impl_->pipeline.maxTotalThreadsPerThreadgroup);
            const MTLSize grid_size = MTLSizeMake(batch_n, 1, 1);
            const MTLSize tg_size = MTLSizeMake(tg_width, 1, 1);
            [enc dispatchThreads:grid_size threadsPerThreadgroup:tg_size];
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];

            if (cmd.status == MTLCommandBufferStatusCompleted) {
                std::memcpy(results.data() + off, [res_buf contents], batch_n * sizeof(AlignmentSpanResult));
            } else {
                for (std::size_t i = off; i < off + batch_n; ++i) {
                    results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
                }
            }
        }
    }
}

}
