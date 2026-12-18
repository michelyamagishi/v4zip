#pragma once
#include "v4zip/dna.hpp"
#include "v4zip/governance/resource_governance.hpp"
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace v4zip::io {

class BinaryFileReader {
#if defined(_WIN32)
    void* handle_ = nullptr;
#else
    int fd_ = -1;
#endif
    std::uint64_t total_size_ = 0;
    std::uint64_t bytes_read_ = 0;

public:
    explicit BinaryFileReader(const std::string& path);
    ~BinaryFileReader();
    BinaryFileReader(const BinaryFileReader&) = delete;
    BinaryFileReader& operator=(const BinaryFileReader&) = delete;

    std::uint64_t total_size() const noexcept { return total_size_; }
    std::uint64_t bytes_read() const noexcept { return bytes_read_; }
    bool eof() const noexcept { return bytes_read_ >= total_size_; }

    std::size_t read_up_to(std::uint8_t* dst, std::size_t max_bytes);
    Bytes read_exact_or_eof(std::size_t max_bytes);
};

class AtomicFileWriter {
#if defined(_WIN32)
    void* file_handle_ = nullptr;
#else
    int parent_fd_ = -1;
    int file_fd_ = -1;
#endif
    std::string target_path_;
    std::string parent_dir_path_;
    std::string filename_;
    std::string temp_name_;
    std::string temp_full_path_;
    std::uint64_t bytes_written_ = 0;
    bool committed_ = false;

    void ensure_temp_open();

public:
    explicit AtomicFileWriter(const std::string& path);
    ~AtomicFileWriter();
    AtomicFileWriter(const AtomicFileWriter&) = delete;
    AtomicFileWriter& operator=(const AtomicFileWriter&) = delete;

    const std::string& parent_directory() const noexcept { return parent_dir_path_; }
    std::uint64_t bytes_written() const noexcept { return bytes_written_; }

    void write_flushed(
        const std::uint8_t* data,
        std::size_t length,
        governance::DiskSpaceGovernor& disk_governor,
        std::uint64_t chunk_input_bytes);

    void write_flushed(
        const Bytes& data,
        governance::DiskSpaceGovernor& disk_governor,
        std::uint64_t chunk_input_bytes) {
        write_flushed(data.data(), data.size(), disk_governor, chunk_input_bytes);
    }

    void commit();
};

class PublishedFileRollbackGuard {
    std::vector<std::string> created_paths_;
    bool committed_ = false;

public:
    PublishedFileRollbackGuard() = default;
    ~PublishedFileRollbackGuard();
    PublishedFileRollbackGuard(const PublishedFileRollbackGuard&) = delete;
    PublishedFileRollbackGuard& operator=(const PublishedFileRollbackGuard&) = delete;

    void track(const std::string& path) { created_paths_.push_back(path); }
    void release() noexcept { committed_ = true; }
};

Bytes read_small_control_file(const std::string& path, std::size_t max_allowed_bytes);

}
