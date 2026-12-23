#pragma once
#include "v4zip/archive.hpp"
#include "v4zip/governance/resource_governance.hpp"
#include <cstddef>
#include <cstdint>
#include <string>

namespace v4zip::io {

struct PipelineOptions {
    bool fastq = false;
    bool disk_swap = false;
    CompressionProfile profile = CompressionProfile::MaxCompression;
    std::size_t max_output_bytes = std::size_t{1} << 30;
    std::size_t split_size_bytes = 0;
    std::size_t chunk_size_bytes = 0;
    std::uint64_t memory_limit_bytes = 0;
    std::uint64_t page_size_bytes = 0;
};

struct PipelineStats {
    std::uint64_t input_bytes = 0;
    std::uint64_t output_bytes = 0;
    std::size_t frames_processed = 0;
    std::uint64_t page_cap_bytes = 0;
};

class ArchiveStreamPipeline {
    const governance::SystemMemoryPort& memory_port_;
    governance::DiskSpaceGovernor& disk_governor_;

public:
    ArchiveStreamPipeline(
        const governance::SystemMemoryPort& memory_port,
        governance::DiskSpaceGovernor& disk_governor) noexcept
        : memory_port_(memory_port),
          disk_governor_(disk_governor) {}

    PipelineStats compress_file(
        const std::string& input_path,
        const std::string& output_path,
        const PipelineOptions& options);

    PipelineStats decompress_file(
        const std::string& input_path,
        const std::string& output_path,
        const PipelineOptions& options);
};

}
