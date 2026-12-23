#include "io/atomic_file_stream.hpp"
#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <system_error>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <process.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace v4zip::io {

namespace {

[[noreturn]] void sys_fail(const char* action) {
#if defined(_WIN32)
    throw std::runtime_error(std::string(action) + " (win32 error " + std::to_string(::GetLastError()) + ")");
#else
    throw std::runtime_error(std::string(action) + ": " + std::strerror(errno));
#endif
}

}

BinaryFileReader::BinaryFileReader(const std::string& path) {
#if defined(_WIN32)
    HANDLE h = ::CreateFileA(
        path.c_str(), GENERIC_READ, FILE_SHARE_READ, nullptr,
        OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL | FILE_FLAG_SEQUENTIAL_SCAN, nullptr);
    if (h == INVALID_HANDLE_VALUE) sys_fail("open input");
    if (::GetFileType(h) != FILE_TYPE_DISK) {
        ::CloseHandle(h);
        throw std::runtime_error("input must be a regular file");
    }
    LARGE_INTEGER sz{};
    if (!::GetFileSizeEx(h, &sz) || sz.QuadPart < 0) {
        ::CloseHandle(h);
        sys_fail("stat input");
    }
    handle_ = reinterpret_cast<void*>(h);
    total_size_ = static_cast<std::uint64_t>(sz.QuadPart);
#else
    int flags = O_RDONLY | O_NONBLOCK | O_CLOEXEC;
    fd_ = ::open(path.c_str(), flags);
    if (fd_ < 0) sys_fail("open input");
    struct stat info{};
    if (::fstat(fd_, &info) < 0) {
        const int saved = errno;
        ::close(fd_);
        fd_ = -1;
        errno = saved;
        sys_fail("stat input");
    }
    if (!S_ISREG(info.st_mode)) {
        ::close(fd_);
        fd_ = -1;
        throw std::runtime_error("input must be a regular file");
    }
    if (info.st_size < 0) {
        ::close(fd_);
        fd_ = -1;
        throw std::runtime_error("invalid negative input file size");
    }
    total_size_ = static_cast<std::uint64_t>(info.st_size);
#endif
}

BinaryFileReader::~BinaryFileReader() {
#if defined(_WIN32)
    if (handle_) ::CloseHandle(reinterpret_cast<HANDLE>(handle_));
#else
    if (fd_ >= 0) ::close(fd_);
#endif
}

std::size_t BinaryFileReader::read_up_to(std::uint8_t* dst, std::size_t max_bytes) {
    std::size_t total = 0;
    while (total < max_bytes) {
        const std::size_t chunk = std::min<std::size_t>(max_bytes - total, 1u << 20);
#if defined(_WIN32)
        DWORD got = 0;
        if (!::ReadFile(reinterpret_cast<HANDLE>(handle_), dst + total, static_cast<DWORD>(chunk), &got, nullptr)) {
            sys_fail("read input");
        }
        if (got == 0) break;
        total += static_cast<std::size_t>(got);
        bytes_read_ += static_cast<std::uint64_t>(got);
#else
        const auto n = ::read(fd_, dst + total, chunk);
        if (n < 0) {
            if (errno == EINTR) continue;
            sys_fail("read input");
        }
        if (n == 0) break;
        total += static_cast<std::size_t>(n);
        bytes_read_ += static_cast<std::uint64_t>(n);
#endif
    }
    return total;
}

Bytes BinaryFileReader::read_exact_or_eof(std::size_t max_bytes) {
    const std::uint64_t rem = total_size_ > bytes_read_ ? (total_size_ - bytes_read_) : 0;
    const std::size_t alloc = static_cast<std::size_t>(std::min<std::uint64_t>(max_bytes, rem + 4096ull));
    Bytes out(alloc);
    const std::size_t n = read_up_to(out.data(), out.size());
    out.resize(n);
    while (out.size() < max_bytes) {
        std::uint8_t probe[4096];
        const std::size_t step = std::min<std::size_t>(sizeof(probe), max_bytes - out.size());
        const std::size_t extra = read_up_to(probe, step);
        if (extra == 0) break;
        out.insert(out.end(), probe, probe + extra);
    }
    return out;
}

AtomicFileWriter::AtomicFileWriter(const std::string& path)
    : target_path_(path),
      filename_(std::filesystem::path(path).filename().string()) {
    auto dir = std::filesystem::path(path).parent_path();
    parent_dir_path_ = dir.empty() ? "." : dir.string();
    if (filename_.empty() || filename_ == "." || filename_ == "..") {
        throw std::runtime_error("invalid output filename");
    }
#if defined(_WIN32)
    const DWORD attrs = ::GetFileAttributesA(path.c_str());
    if (attrs != INVALID_FILE_ATTRIBUTES) {
        throw std::runtime_error("output already exists; refusing to overwrite");
    }
    const DWORD err = ::GetLastError();
    if (err != ERROR_FILE_NOT_FOUND) sys_fail("inspect output");
#else
    parent_fd_ = ::open(parent_dir_path_.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (parent_fd_ < 0) sys_fail("open output directory");
    struct stat info{};
    if (::fstatat(parent_fd_, filename_.c_str(), &info, AT_SYMLINK_NOFOLLOW) == 0) {
        ::close(parent_fd_);
        parent_fd_ = -1;
        throw std::runtime_error("output already exists; refusing to overwrite");
    }
    if (errno != ENOENT) {
        const int saved = errno;
        ::close(parent_fd_);
        parent_fd_ = -1;
        errno = saved;
        sys_fail("inspect output");
    }
#endif
}

AtomicFileWriter::~AtomicFileWriter() {
#if defined(_WIN32)
    if (file_handle_) {
        ::CloseHandle(reinterpret_cast<HANDLE>(file_handle_));
        file_handle_ = nullptr;
    }
    if (!committed_ && !temp_full_path_.empty()) {
        ::DeleteFileA(temp_full_path_.c_str());
    }
#else
    if (file_fd_ >= 0) {
        ::close(file_fd_);
        file_fd_ = -1;
    }
    if (!committed_ && !temp_name_.empty() && parent_fd_ >= 0) {
        ::unlinkat(parent_fd_, temp_name_.c_str(), 0);
    }
    if (parent_fd_ >= 0) {
        ::close(parent_fd_);
        parent_fd_ = -1;
    }
#endif
}

void AtomicFileWriter::ensure_temp_open() {
#if defined(_WIN32)
    if (file_handle_) return;
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
    const int pid = ::_getpid();
    for (unsigned i = 0; i < 100; ++i) {
        temp_name_ = ".v4zip-" + std::to_string(pid) + "-" + std::to_string(nonce) + "-" + std::to_string(i);
        temp_full_path_ = (std::filesystem::path(parent_dir_path_) / temp_name_).string();
        HANDLE h = ::CreateFileA(
            temp_full_path_.c_str(), GENERIC_WRITE, 0, nullptr,
            CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (h != INVALID_HANDLE_VALUE) {
            file_handle_ = reinterpret_cast<void*>(h);
            return;
        }
        if (::GetLastError() != ERROR_FILE_EXISTS) {
            temp_name_.clear();
            temp_full_path_.clear();
            sys_fail("create temporary output");
        }
        temp_name_.clear();
        temp_full_path_.clear();
    }
    throw std::runtime_error("cannot reserve temporary output filename");
#else
    if (file_fd_ >= 0) return;
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
    for (unsigned i = 0; i < 100; ++i) {
        temp_name_ = ".v4zip-" + std::to_string(::getpid()) + "-" + std::to_string(nonce) + "-" + std::to_string(i);
        int flags = O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC;
#ifdef O_NOFOLLOW
        flags |= O_NOFOLLOW;
#endif
        const int fd = ::openat(parent_fd_, temp_name_.c_str(), flags, 0600);
        if (fd >= 0) {
            file_fd_ = fd;
            return;
        }
        if (errno != EEXIST) {
            temp_name_.clear();
            sys_fail("create temporary output");
        }
        temp_name_.clear();
    }
    throw std::runtime_error("cannot reserve temporary output filename");
#endif
}

void AtomicFileWriter::write_flushed(
    const std::uint8_t* data,
    std::size_t length,
    governance::DiskSpaceGovernor& disk_governor,
    std::uint64_t chunk_input_bytes) {
    disk_governor.verify_before_flush(parent_dir_path_, length, chunk_input_bytes, false);
    ensure_temp_open();

    std::size_t pos = 0;
    while (pos < length) {
        const std::size_t step = std::min<std::size_t>(length - pos, 1u << 20);
#if defined(_WIN32)
        DWORD written = 0;
        if (!::WriteFile(reinterpret_cast<HANDLE>(file_handle_), data + pos, static_cast<DWORD>(step), &written, nullptr)) {
            const DWORD err = ::GetLastError();
            if (err == ERROR_DISK_FULL || err == ERROR_HANDLE_DISK_FULL) {
                disk_governor.verify_before_flush(parent_dir_path_, length - pos, 0, true);
                continue;
            }
            sys_fail("write output");
        }
        if (written == 0) throw std::runtime_error("zero-length output write");
        pos += static_cast<std::size_t>(written);
        bytes_written_ += static_cast<std::uint64_t>(written);
#else
        const auto n = ::write(file_fd_, data + pos, step);
        if (n < 0) {
            if (errno == EINTR) continue;
            if (errno == ENOSPC) {
                disk_governor.verify_before_flush(parent_dir_path_, length - pos, 0, true);
                continue;
            }
            sys_fail("write output");
        }
        if (n == 0) throw std::runtime_error("zero-length output write");
        pos += static_cast<std::size_t>(n);
        bytes_written_ += static_cast<std::uint64_t>(n);
#endif
    }
    disk_governor.record_completed_flush(chunk_input_bytes, length);
}

void AtomicFileWriter::commit() {
    ensure_temp_open();
#if defined(_WIN32)
    if (!::FlushFileBuffers(reinterpret_cast<HANDLE>(file_handle_))) sys_fail("flush output");
    ::CloseHandle(reinterpret_cast<HANDLE>(file_handle_));
    file_handle_ = nullptr;
    if (!::MoveFileExA(temp_full_path_.c_str(), target_path_.c_str(), 0)) {
        sys_fail("publish output (overwrite refused)");
    }
    committed_ = true;
    temp_name_.clear();
    temp_full_path_.clear();
#else
    if (::fsync(file_fd_) < 0) sys_fail("flush output");
    if (::linkat(parent_fd_, temp_name_.c_str(), parent_fd_, filename_.c_str(), 0) < 0) {
        sys_fail("publish output (overwrite refused)");
    }
    ::unlinkat(parent_fd_, temp_name_.c_str(), 0);
    committed_ = true;
    temp_name_.clear();
    (void)::fsync(parent_fd_);
#endif
}

PublishedFileRollbackGuard::~PublishedFileRollbackGuard() {
    if (committed_) return;
    std::error_code ec;
    for (const auto& p : created_paths_) {
        std::filesystem::remove(p, ec);
    }
}

Bytes read_small_control_file(const std::string& path, std::size_t max_allowed_bytes) {
    BinaryFileReader reader(path);
    if (reader.total_size() > max_allowed_bytes) {
        throw std::runtime_error("control file exceeds maximum allowed size");
    }
    return reader.read_exact_or_eof(max_allowed_bytes);
}

}
