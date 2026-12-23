#include "io/disk_sequence_swap_store.hpp"
#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <stdexcept>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <process.h>
#else
#include <fcntl.h>
#include <unistd.h>
#endif

namespace v4zip::io {

namespace {

[[noreturn]] void swap_sys_fail(const char* action) {
#if defined(_WIN32)
    throw std::runtime_error(std::string(action) + " (win32 error " + std::to_string(::GetLastError()) + ")");
#else
    throw std::runtime_error(std::string(action) + ": " + std::strerror(errno));
#endif
}

inline std::uint64_t reverse_32_dibits(std::uint64_t w) noexcept {
    std::uint64_t x = ((w >> 2u) & 0x3333333333333333ull) | ((w & 0x3333333333333333ull) << 2u);
    x = ((x >> 4u) & 0x0F0F0F0F0F0F0F0Full) | ((x & 0x0F0F0F0F0F0F0F0Full) << 4u);
    x = ((x >> 8u) & 0x00FF00FF00FF00FFull) | ((x & 0x00FF00FF00FF00FFull) << 8u);
    x = ((x >> 16u) & 0x0000FFFF0000FFFFull) | ((x & 0x0000FFFF0000FFFFull) << 16u);
    return (x >> 32u) | (x << 32u);
}

}

DiskBacked2BitSequenceAdapter::DiskBacked2BitSequenceAdapter(
    const std::string& swap_directory,
    governance::DiskSpaceGovernor* disk_governor)
    : directory_path_(swap_directory.empty() ? "." : swap_directory),
      disk_governor_(disk_governor) {
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
#if defined(_WIN32)
    const int pid = ::_getpid();
    for (unsigned i = 0; i < 100; ++i) {
        const auto name = ".v4zip-swap-" + std::to_string(pid) + "-" + std::to_string(nonce) + "-" + std::to_string(i) + ".2bit";
        const auto full = (std::filesystem::path(directory_path_) / name).string();
        HANDLE h = ::CreateFileA(
            full.c_str(), GENERIC_READ | GENERIC_WRITE, 0, nullptr, CREATE_NEW,
            FILE_ATTRIBUTE_TEMPORARY | FILE_FLAG_RANDOM_ACCESS | FILE_FLAG_DELETE_ON_CLOSE, nullptr);
        if (h != INVALID_HANDLE_VALUE) {
            handle_ = reinterpret_cast<void*>(h);
            return;
        }
        if (::GetLastError() != ERROR_FILE_EXISTS) swap_sys_fail("create disk swap store");
    }
    throw std::runtime_error("cannot reserve disk swap filename");
#else
    const int pid = static_cast<int>(::getpid());
    for (unsigned i = 0; i < 100; ++i) {
        const auto name = ".v4zip-swap-" + std::to_string(pid) + "-" + std::to_string(nonce) + "-" + std::to_string(i) + ".2bit";
        const auto full = (std::filesystem::path(directory_path_) / name).string();
        int flags = O_RDWR | O_CREAT | O_EXCL | O_CLOEXEC;
#ifdef O_NOFOLLOW
        flags |= O_NOFOLLOW;
#endif
        const int fd = ::open(full.c_str(), flags, 0600);
        if (fd >= 0) {
            ::unlink(full.c_str());
            fd_ = fd;
            return;
        }
        if (errno != EEXIST) swap_sys_fail("create disk swap store");
    }
    throw std::runtime_error("cannot reserve disk swap filename");
#endif
}

DiskBacked2BitSequenceAdapter::~DiskBacked2BitSequenceAdapter() {
#if defined(_WIN32)
    if (handle_) ::CloseHandle(reinterpret_cast<HANDLE>(handle_));
#else
    if (fd_ >= 0) ::close(fd_);
#endif
}

void DiskBacked2BitSequenceAdapter::invalidate_block_locked(std::uint64_t block_id) noexcept {
    auto& set = cache_[static_cast<std::size_t>(block_id & (kCacheSets - 1u))];
    for (auto& line : set) {
        if (line.block_id == block_id) {
            line.block_id = ~0ull;
            line.valid_bytes = 0;
        }
    }
}

void DiskBacked2BitSequenceAdapter::write_raw_bytes(const std::uint8_t* ptr, std::size_t len) {
    if (len == 0) return;
    if (disk_governor_) {
        disk_governor_->verify_before_flush(directory_path_, len, 0, false);
    }
    const std::uint64_t start_byte = flushed_full_bytes_;
    std::size_t pos = 0;
    while (pos < len) {
        const std::size_t step = std::min<std::size_t>(len - pos, 1u << 20);
        const std::uint64_t file_off = start_byte + pos;
#if defined(_WIN32)
        OVERLAPPED ov{};
        ov.Offset = static_cast<DWORD>(file_off & 0xFFFFFFFFull);
        ov.OffsetHigh = static_cast<DWORD>(file_off >> 32u);
        DWORD written = 0;
        if (!::WriteFile(reinterpret_cast<HANDLE>(handle_), ptr + pos, static_cast<DWORD>(step), &written, &ov)) {
            const DWORD err = ::GetLastError();
            if (disk_governor_ && (err == ERROR_DISK_FULL || err == ERROR_HANDLE_DISK_FULL)) {
                disk_governor_->verify_before_flush(directory_path_, len - pos, 0, true);
                continue;
            }
            swap_sys_fail("write disk swap store");
        }
        if (written == 0) throw std::runtime_error("zero-length swap write");
        pos += static_cast<std::size_t>(written);
#else
        const auto n = ::pwrite(fd_, ptr + pos, step, static_cast<off_t>(file_off));
        if (n < 0) {
            if (errno == EINTR) continue;
            if (errno == ENOSPC && disk_governor_) {
                disk_governor_->verify_before_flush(directory_path_, len - pos, 0, true);
                continue;
            }
            swap_sys_fail("write disk swap store");
        }
        if (n == 0) throw std::runtime_error("zero-length swap write");
        pos += static_cast<std::size_t>(n);
#endif
    }
    flushed_full_bytes_ += len;
    const std::uint64_t first_blk = start_byte >> kBlockShift;
    const std::uint64_t last_blk = (flushed_full_bytes_ - 1u) >> kBlockShift;
    std::lock_guard<std::mutex> lock(cache_mutex_);
    for (std::uint64_t b = first_blk; b <= last_blk; ++b) {
        invalidate_block_locked(b);
    }
}

void DiskBacked2BitSequenceAdapter::append_bases(const std::uint8_t* bases, std::size_t count) {
    if (count == 0) return;
    std::vector<std::uint8_t> packed;
    packed.reserve((count + tail_bases_) / 4u + 1u);

    std::size_t idx = 0;
    while (idx < count && tail_bases_ > 0) {
        tail_byte_ |= static_cast<std::uint8_t>((bases[idx++] & 3u) << (tail_bases_ * 2u));
        ++tail_bases_;
        if (tail_bases_ == 4u) {
            packed.push_back(tail_byte_);
            tail_byte_ = 0;
            tail_bases_ = 0;
        }
    }

    const std::size_t full_quads = (count - idx) >> 2u;
    for (std::size_t q = 0; q < full_quads; ++q) {
        const std::size_t p = idx + (q << 2u);
        const std::uint8_t b = static_cast<std::uint8_t>(
            (bases[p] & 3u) |
            ((bases[p + 1u] & 3u) << 2u) |
            ((bases[p + 2u] & 3u) << 4u) |
            ((bases[p + 3u] & 3u) << 6u));
        packed.push_back(b);
    }
    idx += (full_quads << 2u);

    while (idx < count) {
        tail_byte_ |= static_cast<std::uint8_t>((bases[idx++] & 3u) << (tail_bases_ * 2u));
        ++tail_bases_;
    }

    total_bases_ += count;
    if (!packed.empty()) {
        write_raw_bytes(packed.data(), packed.size());
    }
}

std::uint8_t DiskBacked2BitSequenceAdapter::read_packed_byte_locked(std::uint64_t byte_index) const {
    if (byte_index == flushed_full_bytes_) {
        return tail_byte_;
    }
    const std::uint64_t block_id = byte_index >> kBlockShift;
    const std::size_t in_blk = static_cast<std::size_t>(byte_index & (kBlockBytes - 1u));
    auto& set = cache_[static_cast<std::size_t>(block_id & (kCacheSets - 1u))];

    for (auto& line : set) {
        if (line.block_id == block_id) {
            line.tick = ++access_tick_;
            return line.data[in_blk];
        }
    }

    std::size_t victim = 0;
    for (std::size_t w = 1; w < kCacheWays; ++w) {
        if (set[w].block_id == ~0ull || set[w].tick < set[victim].tick) {
            victim = w;
            if (set[w].block_id == ~0ull) break;
        }
    }

    auto& slot = set[victim];
    if (slot.data.size() != kBlockBytes) {
        slot.data.resize(kBlockBytes);
    }
    const std::uint64_t file_off = block_id << kBlockShift;
    const std::size_t to_read = static_cast<std::size_t>(
        std::min<std::uint64_t>(kBlockBytes, flushed_full_bytes_ - file_off));
    std::size_t got_total = 0;
    while (got_total < to_read) {
#if defined(_WIN32)
        OVERLAPPED ov{};
        const std::uint64_t cur_off = file_off + got_total;
        ov.Offset = static_cast<DWORD>(cur_off & 0xFFFFFFFFull);
        ov.OffsetHigh = static_cast<DWORD>(cur_off >> 32u);
        DWORD got = 0;
        if (!::ReadFile(reinterpret_cast<HANDLE>(handle_), slot.data.data() + got_total,
                        static_cast<DWORD>(to_read - got_total), &got, &ov) || got == 0) {
            swap_sys_fail("read disk swap store");
        }
        got_total += static_cast<std::size_t>(got);
#else
        const auto n = ::pread(
            fd_, slot.data.data() + got_total, to_read - got_total,
            static_cast<off_t>(file_off + got_total));
        if (n < 0) {
            if (errno == EINTR) continue;
            swap_sys_fail("read disk swap store");
        }
        if (n == 0) throw std::runtime_error("unexpected EOF in disk swap store");
        got_total += static_cast<std::size_t>(n);
#endif
    }
    slot.block_id = block_id;
    slot.valid_bytes = got_total;
    slot.tick = ++access_tick_;
    return slot.data[in_blk];
}

std::uint8_t DiskBacked2BitSequenceAdapter::get_base(std::uint64_t global_pos) const {
    if (global_pos >= total_bases_) {
        throw std::runtime_error("disk swap base index out of range");
    }
    std::lock_guard<std::mutex> lock(cache_mutex_);
    const std::uint8_t byte = read_packed_byte_locked(global_pos >> 2u);
    return static_cast<std::uint8_t>((byte >> ((global_pos & 3ull) * 2ull)) & 3u);
}

std::uint64_t DiskBacked2BitSequenceAdapter::slice32_forward(
    std::uint64_t global_pos,
    unsigned valid_bases) const {
    if (valid_bases == 0u) return 0ull;
    const unsigned count = std::min<unsigned>(32u, valid_bases);
    std::lock_guard<std::mutex> lock(cache_mutex_);

    const std::uint64_t start_byte = global_pos >> 2u;
    if (count == 32u && start_byte + 9ull <= flushed_full_bytes_) {
        const std::uint64_t blk = start_byte >> kBlockShift;
        const std::size_t in_blk = static_cast<std::size_t>(start_byte & (kBlockBytes - 1u));
        if (in_blk + 9u <= kBlockBytes) {
            (void)read_packed_byte_locked(start_byte);
            const auto& set = cache_[static_cast<std::size_t>(blk & (kCacheSets - 1u))];
            for (const auto& line : set) {
                if (line.block_id == blk && in_blk + 9u <= line.valid_bytes) {
                    std::uint64_t w0 = 0;
                    std::memcpy(&w0, line.data.data() + in_blk, 8u);
                    const unsigned sh = static_cast<unsigned>((global_pos & 3ull) * 2ull);
                    if (sh == 0u) return w0;
                    const std::uint64_t b8 = line.data[in_blk + 8u];
                    return (w0 >> sh) | (b8 << (64u - sh));
                }
            }
        }
    }

    std::uint64_t word = 0;
    for (unsigned k = 0; k < count; ++k) {
        const std::uint64_t p = global_pos + k;
        const std::uint8_t byte = read_packed_byte_locked(p >> 2u);
        const std::uint64_t b = (byte >> ((p & 3ull) * 2ull)) & 3u;
        word |= (b << (k * 2u));
    }
    return word;
}

std::uint64_t DiskBacked2BitSequenceAdapter::slice32_reverse(
    std::uint64_t global_last_pos,
    unsigned valid_bases) const {
    if (valid_bases == 0u) return 0ull;
    const unsigned count = std::min<unsigned>(32u, valid_bases);
    if (count == 32u && global_last_pos >= 31ull) {
        const std::uint64_t fwd32 = slice32_forward(global_last_pos - 31ull, 32u);
        return reverse_32_dibits(fwd32);
    }

    std::lock_guard<std::mutex> lock(cache_mutex_);
    std::uint64_t word = 0;
    for (unsigned k = 0; k < count; ++k) {
        const std::uint64_t p = global_last_pos - k;
        const std::uint8_t byte = read_packed_byte_locked(p >> 2u);
        const std::uint64_t b = (byte >> ((p & 3ull) * 2ull)) & 3u;
        word |= (b << (k * 2u));
    }
    return word;
}

}
