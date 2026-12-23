#pragma once
#include "v4zip/compute/motif_alignment.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace v4zip::governance {

struct HostMemorySnapshot {
    std::uint64_t total_bytes = 0;
    std::uint64_t available_bytes = 0;
};

class SystemMemoryPort {
public:
    virtual ~SystemMemoryPort() = default;
    virtual HostMemorySnapshot query_host_memory() const noexcept = 0;
};

struct MemoryBudgetPlan {
    compute::MemoryTopology topology = compute::MemoryTopology::CpuOnly;
    std::uint64_t host_ceiling_bytes = 0;
    std::uint64_t device_vram_budget_bytes = 0;
    std::uint64_t codec_reserve_bytes = 0;
    std::uint64_t max_single_frame_input_bytes = 0;
    std::uint64_t stream_window_bytes = 0;
    unsigned max_parallel_workers = 1;
    bool low_memory_sequential_codec = false;
    bool requires_multi_frame_streaming = false;
};

class HeterogeneousMemoryGovernor {
public:
    static constexpr std::uint64_t kMiB = 1024ull * 1024ull;
    static constexpr std::uint64_t kMinimumMemoryLimitBytes = 656ull * kMiB;
    static constexpr std::uint64_t kCpuCodecReserveBytes = 640ull * kMiB;
    static constexpr std::uint64_t kUnifiedCodecAndGpuReserveBytes = 736ull * kMiB;
    static constexpr std::uint64_t kDiscreteHostReserveBytes = 672ull * kMiB;
    static constexpr std::uint64_t kDiscreteVramStagingReserveBytes = 32ull * kMiB;
    static constexpr std::uint64_t kMinWindowBytes = 4ull * kMiB;
    static constexpr std::uint64_t kEdgeDevicePageBytes = 16ull * kMiB;
    static constexpr std::uint64_t kMidDevicePageBytes = 64ull * kMiB;
    static constexpr std::uint64_t kDefaultMaxStreamWindowBytes = 256ull * kMiB;
    static constexpr std::uint64_t kMaxSingleFrameBytes = 1536ull * kMiB;

    static MemoryBudgetPlan plan(
        const HostMemorySnapshot& host,
        const compute::AcceleratorMemoryProfile& accel,
        std::uint64_t input_file_bytes,
        std::uint64_t user_memory_limit_bytes = 0,
        std::uint64_t user_page_size_bytes = 0) {
        if (user_memory_limit_bytes > 0 && user_memory_limit_bytes < kMinimumMemoryLimitBytes) {
            throw std::runtime_error("--memory-limit must be at least 656M to hold V4 ontological models");
        }

        MemoryBudgetPlan out{};
        out.topology = accel.topology;
        if (accel.topology == compute::MemoryTopology::UnifiedHostDevice) {
            out.codec_reserve_bytes = kUnifiedCodecAndGpuReserveBytes;
        } else if (accel.topology == compute::MemoryTopology::DiscreteDeviceVram) {
            out.codec_reserve_bytes = kDiscreteHostReserveBytes;
        } else {
            out.codec_reserve_bytes = kCpuCodecReserveBytes;
        }

        const std::uint64_t phys = host.total_bytes > 0 ? host.total_bytes : (4096ull * kMiB);
        if (user_memory_limit_bytes > 0) {
            out.host_ceiling_bytes = user_memory_limit_bytes;
        } else {
            const std::uint64_t avail = host.available_bytes > 0 ? host.available_bytes : (phys / 2ull);
            const std::uint64_t by_phys = (phys * 30ull) / 100ull;
            const std::uint64_t by_avail = (avail * 60ull) / 100ull;
            out.host_ceiling_bytes = std::max<std::uint64_t>(
                out.codec_reserve_bytes + 64ull * kMiB,
                std::min<std::uint64_t>(by_phys, by_avail));
        }

        const std::uint64_t effective_reserve = std::min<std::uint64_t>(
            out.codec_reserve_bytes,
            out.host_ceiling_bytes > 16ull * kMiB ? out.host_ceiling_bytes - 16ull * kMiB : 0ull);
        const std::uint64_t dynamic_host_pool = out.host_ceiling_bytes - effective_reserve;

        std::uint64_t tier_page_cap = kDefaultMaxStreamWindowBytes;
        if (phys <= 4096ull * kMiB) tier_page_cap = kEdgeDevicePageBytes;
        else if (phys <= 12288ull * kMiB) tier_page_cap = kMidDevicePageBytes;

        const std::uint64_t requested_page = user_page_size_bytes > 0
            ? std::clamp<std::uint64_t>(user_page_size_bytes, kMinWindowBytes, kMaxSingleFrameBytes)
            : tier_page_cap;

        const std::uint64_t ram_safe_cap = std::clamp<std::uint64_t>(
            dynamic_host_pool / 4ull, kMinWindowBytes, kMaxSingleFrameBytes);
        std::uint64_t window_cap = std::min<std::uint64_t>(requested_page, ram_safe_cap);
        if (user_memory_limit_bytes > 0 && user_page_size_bytes == 0) {
            window_cap = std::min<std::uint64_t>(
                window_cap, std::clamp<std::uint64_t>(dynamic_host_pool / 6ull, kMinWindowBytes, tier_page_cap));
        }
        std::uint64_t single_cap = window_cap;

        if (accel.topology == compute::MemoryTopology::DiscreteDeviceVram && accel.device_available_bytes > 0) {
            out.device_vram_budget_bytes = (accel.device_available_bytes * 50ull) / 100ull;
            if (accel.max_single_buffer_bytes > 0) {
                out.device_vram_budget_bytes = std::min<std::uint64_t>(
                    out.device_vram_budget_bytes, accel.max_single_buffer_bytes * 2ull);
            }
            if (out.device_vram_budget_bytes > kDiscreteVramStagingReserveBytes + 8ull * kMiB) {
                const std::uint64_t vram_seq_bytes = out.device_vram_budget_bytes - kDiscreteVramStagingReserveBytes;
                const std::uint64_t vram_input_cap = vram_seq_bytes * 2ull;
                if (vram_input_cap >= 16ull * kMiB) {
                    window_cap = std::min<std::uint64_t>(window_cap, vram_input_cap);
                    single_cap = std::min<std::uint64_t>(single_cap, vram_input_cap);
                }
            }
        } else if (accel.topology == compute::MemoryTopology::UnifiedHostDevice && accel.max_single_buffer_bytes > 0) {
            const std::uint64_t unified_buf_cap = accel.max_single_buffer_bytes * 2ull;
            single_cap = std::min<std::uint64_t>(single_cap, unified_buf_cap);
            window_cap = std::min<std::uint64_t>(window_cap, unified_buf_cap);
        }

        out.max_single_frame_input_bytes = single_cap;
        out.stream_window_bytes = std::min<std::uint64_t>(window_cap, single_cap);
        out.low_memory_sequential_codec = (out.host_ceiling_bytes < 2560ull * kMiB);
        const std::uint64_t per_worker_need = 1408ull * kMiB;
        out.max_parallel_workers = static_cast<unsigned>(
            std::clamp<std::uint64_t>(out.host_ceiling_bytes / per_worker_need, 1ull, 4ull));
        out.requires_multi_frame_streaming = (input_file_bytes > out.max_single_frame_input_bytes);
        return out;
    }
};

struct DiskSpaceSnapshot {
    std::uint64_t total_bytes = 0;
    std::uint64_t available_bytes = 0;
};

class DiskSpaceProbePort {
public:
    virtual ~DiskSpaceProbePort() = default;
    virtual DiskSpaceSnapshot query_space(const std::string& directory_path) const = 0;
};

struct DiskFlushAlert {
    std::string target_directory;
    std::uint64_t available_bytes = 0;
    std::uint64_t pending_flush_bytes = 0;
    std::uint64_t estimated_remaining_bytes = 0;
    std::uint64_t safety_headroom_bytes = 0;
    std::uint64_t recommended_cleanup_bytes = 0;
    std::uint64_t processed_input_bytes = 0;
    std::uint64_t total_input_bytes = 0;
    bool is_hard_shortfall = false;
    bool triggered_by_enospc = false;
};

enum class UserFlushDecision : std::uint8_t {
    RetryAfterCleanup = 0,
    ProceedCurrentFlush = 1,
    AbortOperation = 2
};

class OperationAbortedError : public std::runtime_error {
public:
    explicit OperationAbortedError(const std::string& msg) : std::runtime_error(msg) {}
};

class DiskSpaceDecisionPort {
public:
    virtual ~DiskSpaceDecisionPort() = default;
    virtual UserFlushDecision request_user_decision(const DiskFlushAlert& alert) = 0;
};

inline std::string format_human_bytes(std::uint64_t bytes) {
    char buf[64];
    constexpr double kKiB = 1024.0;
    constexpr double kMiB = 1024.0 * 1024.0;
    constexpr double kGiB = 1024.0 * 1024.0 * 1024.0;
    constexpr double kTiB = 1024.0 * 1024.0 * 1024.0 * 1024.0;
    if (bytes >= static_cast<std::uint64_t>(kTiB)) {
        std::snprintf(buf, sizeof(buf), "%.2f TiB", static_cast<double>(bytes) / kTiB);
    } else if (bytes >= static_cast<std::uint64_t>(kGiB)) {
        std::snprintf(buf, sizeof(buf), "%.2f GiB", static_cast<double>(bytes) / kGiB);
    } else if (bytes >= static_cast<std::uint64_t>(kMiB)) {
        std::snprintf(buf, sizeof(buf), "%.2f MiB", static_cast<double>(bytes) / kMiB);
    } else if (bytes >= static_cast<std::uint64_t>(kKiB)) {
        std::snprintf(buf, sizeof(buf), "%.2f KiB", static_cast<double>(bytes) / kKiB);
    } else {
        std::snprintf(buf, sizeof(buf), "%llu B", static_cast<unsigned long long>(bytes));
    }
    return std::string(buf);
}

class RemainingSpaceEstimator {
public:
    static std::uint64_t estimate(
        std::uint64_t pending_flush_bytes,
        std::uint64_t current_chunk_input_bytes,
        std::uint64_t processed_input_before_chunk,
        std::uint64_t total_input_bytes,
        std::uint64_t written_output_before_chunk,
        std::uint64_t exact_total_output_bytes,
        bool is_decompression) noexcept {
        if (exact_total_output_bytes > 0 && exact_total_output_bytes >= written_output_before_chunk) {
            return std::max<std::uint64_t>(pending_flush_bytes, exact_total_output_bytes - written_output_before_chunk);
        }
        const std::uint64_t seen_in = processed_input_before_chunk + current_chunk_input_bytes;
        const std::uint64_t seen_out = written_output_before_chunk + pending_flush_bytes;
        if (total_input_bytes <= seen_in) {
            return pending_flush_bytes;
        }
        const std::uint64_t rem_in = total_input_bytes - seen_in;
        double ratio = is_decompression ? 16.0 : 0.25;
        if (seen_in > 0 && seen_out > 0) {
            ratio = (static_cast<double>(seen_out) / static_cast<double>(seen_in)) * 1.15;
        }
        if (!is_decompression) {
            ratio = std::clamp(ratio, 0.02, 1.05);
        } else {
            ratio = std::clamp(ratio, 1.0, 40.0);
        }
        const auto future_bytes = static_cast<std::uint64_t>(static_cast<double>(rem_in) * ratio);
        return pending_flush_bytes + future_bytes;
    }
};

class DiskSpaceGovernor {
    const DiskSpaceProbePort& probe_;
    DiskSpaceDecisionPort& decision_port_;
    std::uint64_t custom_headroom_bytes_ = 0;
    bool headroom_set_ = false;
    std::uint64_t total_input_bytes_ = 0;
    std::uint64_t processed_input_bytes_ = 0;
    std::uint64_t written_output_bytes_ = 0;
    std::uint64_t exact_total_output_bytes_ = 0;
    bool is_decompression_ = false;
    bool soft_margin_waived_ = false;

    std::uint64_t compute_headroom(std::uint64_t volume_total) const noexcept {
        if (headroom_set_) return custom_headroom_bytes_;
        constexpr std::uint64_t kMiB = 1024ull * 1024ull;
        if (volume_total == 0) return 64ull * kMiB;
        return std::clamp<std::uint64_t>(volume_total / 100ull, 64ull * kMiB, 512ull * kMiB);
    }

public:
    DiskSpaceGovernor(
        const DiskSpaceProbePort& probe,
        DiskSpaceDecisionPort& decision_port,
        std::uint64_t custom_headroom_bytes = 0,
        bool headroom_explicit = false)
        : probe_(probe),
          decision_port_(decision_port),
          custom_headroom_bytes_(custom_headroom_bytes),
          headroom_set_(headroom_explicit) {}

    void begin_job(
        std::uint64_t total_input_bytes,
        bool is_decompression,
        std::uint64_t exact_total_output_bytes = 0) noexcept {
        total_input_bytes_ = total_input_bytes;
        processed_input_bytes_ = 0;
        written_output_bytes_ = 0;
        exact_total_output_bytes_ = exact_total_output_bytes;
        is_decompression_ = is_decompression;
        soft_margin_waived_ = false;
    }

    void record_completed_flush(std::uint64_t chunk_input_bytes, std::uint64_t flushed_output_bytes) noexcept {
        processed_input_bytes_ += chunk_input_bytes;
        written_output_bytes_ += flushed_output_bytes;
    }

    void verify_before_flush(
        const std::string& target_directory,
        std::uint64_t pending_flush_bytes,
        std::uint64_t current_chunk_input_bytes,
        bool triggered_by_enospc = false) {
        for (;;) {
            const auto snap = probe_.query_space(target_directory);
            const std::uint64_t headroom = compute_headroom(snap.total_bytes);
            const std::uint64_t est_rem = RemainingSpaceEstimator::estimate(
                pending_flush_bytes,
                current_chunk_input_bytes,
                processed_input_bytes_,
                total_input_bytes_,
                written_output_bytes_,
                exact_total_output_bytes_,
                is_decompression_);
            const std::uint64_t target_free = est_rem + headroom;
            const bool hard = triggered_by_enospc || (snap.available_bytes < pending_flush_bytes);
            const bool critical_floor = snap.available_bytes < pending_flush_bytes + 16ull * 1024ull * 1024ull;
            const bool soft = snap.available_bytes < target_free;

            if (!hard && (!soft || (soft_margin_waived_ && !critical_floor))) {
                return;
            }

            const std::uint64_t needed_total = std::max<std::uint64_t>(pending_flush_bytes, target_free);
            const std::uint64_t shortfall = needed_total > snap.available_bytes
                ? (needed_total - snap.available_bytes)
                : pending_flush_bytes;

            DiskFlushAlert alert{
                target_directory,
                snap.available_bytes,
                pending_flush_bytes,
                est_rem,
                headroom,
                shortfall,
                processed_input_bytes_,
                total_input_bytes_,
                hard,
                triggered_by_enospc
            };

            const auto decision = decision_port_.request_user_decision(alert);
            if (decision == UserFlushDecision::AbortOperation) {
                throw OperationAbortedError(
                    "operation aborted due to insufficient disk space on '" + target_directory +
                    "' (available: " + format_human_bytes(snap.available_bytes) +
                    ", estimated required: " + format_human_bytes(needed_total) +
                    "); temporary files cleaned up");
            }
            if (decision == UserFlushDecision::ProceedCurrentFlush && !hard) {
                soft_margin_waived_ = true;
                return;
            }
            triggered_by_enospc = false;
        }
    }
};

}
