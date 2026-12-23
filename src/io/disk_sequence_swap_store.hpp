#pragma once
#include "v4zip/governance/resource_governance.hpp"
#include "v4zip/ontology/historical_sequence_port.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <string>
#include <vector>

namespace v4zip::io {

class DiskBacked2BitSequenceAdapter final : public ontology::HistoricalSequenceStorePort {
    static constexpr std::size_t kBlockShift = 17;
    static constexpr std::size_t kBlockBytes = std::size_t{1} << kBlockShift;
    static constexpr std::size_t kCacheSets = 64;
    static constexpr std::size_t kCacheWays = 4;

    struct CacheLine {
        std::uint64_t block_id = ~0ull;
        std::uint64_t tick = 0;
        std::size_t valid_bytes = 0;
        std::vector<std::uint8_t> data;
    };

#if defined(_WIN32)
    void* handle_ = nullptr;
#else
    int fd_ = -1;
#endif
    std::string directory_path_;
    governance::DiskSpaceGovernor* disk_governor_ = nullptr;
    std::uint64_t total_bases_ = 0;
    std::uint64_t flushed_full_bytes_ = 0;
    std::uint8_t tail_byte_ = 0;
    unsigned tail_bases_ = 0;

    mutable std::mutex cache_mutex_;
    mutable std::uint64_t access_tick_ = 0;
    mutable std::array<std::array<CacheLine, kCacheWays>, kCacheSets> cache_{};

    std::uint8_t read_packed_byte_locked(std::uint64_t byte_index) const;
    void write_raw_bytes(const std::uint8_t* ptr, std::size_t len);
    void invalidate_block_locked(std::uint64_t block_id) noexcept;

public:
    DiskBacked2BitSequenceAdapter(
        const std::string& swap_directory,
        governance::DiskSpaceGovernor* disk_governor = nullptr);
    ~DiskBacked2BitSequenceAdapter() override;

    DiskBacked2BitSequenceAdapter(const DiskBacked2BitSequenceAdapter&) = delete;
    DiskBacked2BitSequenceAdapter& operator=(const DiskBacked2BitSequenceAdapter&) = delete;

    std::uint64_t total_bases() const noexcept override { return total_bases_; }
    void append_bases(const std::uint8_t* bases, std::size_t count) override;
    std::uint8_t get_base(std::uint64_t global_pos) const override;
    std::uint64_t slice32_forward(std::uint64_t global_pos, unsigned valid_bases) const override;
    std::uint64_t slice32_reverse(std::uint64_t global_last_pos, unsigned valid_bases) const override;
};

}
