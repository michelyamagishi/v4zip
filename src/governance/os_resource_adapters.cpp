#include "governance/os_resource_adapters.hpp"
#include <cctype>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <io.h>
#else
#include <fcntl.h>
#include <sys/statvfs.h>
#include <unistd.h>
#if defined(__APPLE__)
#include <mach/mach.h>
#include <sys/sysctl.h>
#endif
#endif

namespace v4zip::governance {

HostMemorySnapshot OsSystemMemoryAdapter::query_host_memory() const noexcept {
    HostMemorySnapshot snap{};
#if defined(_WIN32)
    MEMORYSTATUSEX st{};
    st.dwLength = sizeof(st);
    if (::GlobalMemoryStatusEx(&st)) {
        snap.total_bytes = static_cast<std::uint64_t>(st.ullTotalPhys);
        snap.available_bytes = static_cast<std::uint64_t>(st.ullAvailPhys);
    }
#elif defined(__APPLE__)
    std::uint64_t memsize = 0;
    std::size_t len = sizeof(memsize);
    if (::sysctlbyname("hw.memsize", &memsize, &len, nullptr, 0) == 0) {
        snap.total_bytes = memsize;
    }
    vm_size_t page_size = 4096;
    mach_port_t host_port = ::mach_host_self();
    ::host_page_size(host_port, &page_size);
    vm_statistics64_data_t vm_stat{};
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    if (::host_statistics64(host_port, HOST_VM_INFO64, reinterpret_cast<host_info64_t>(&vm_stat), &count) == KERN_SUCCESS) {
        const std::uint64_t reclaimable_pages =
            static_cast<std::uint64_t>(vm_stat.free_count) +
            static_cast<std::uint64_t>(vm_stat.inactive_count) +
            static_cast<std::uint64_t>(vm_stat.speculative_count);
        snap.available_bytes = reclaimable_pages * static_cast<std::uint64_t>(page_size);
        if (snap.total_bytes > 0 && snap.available_bytes < snap.total_bytes / 8ull) {
            snap.available_bytes = snap.total_bytes / 4ull;
        }
    } else {
        snap.available_bytes = snap.total_bytes / 2ull;
    }
#else
    std::ifstream meminfo("/proc/meminfo");
    if (meminfo.is_open()) {
        std::string key, unit;
        std::uint64_t val = 0;
        while (meminfo >> key >> val) {
            std::getline(meminfo, unit);
            if (key == "MemTotal:") snap.total_bytes = val * 1024ull;
            else if (key == "MemAvailable:") snap.available_bytes = val * 1024ull;
        }
    }
    if (snap.total_bytes == 0) {
        const long pages = ::sysconf(_SC_PHYS_PAGES);
        const long psize = ::sysconf(_SC_PAGESIZE);
        if (pages > 0 && psize > 0) {
            snap.total_bytes = static_cast<std::uint64_t>(pages) * static_cast<std::uint64_t>(psize);
        }
    }
    if (snap.available_bytes == 0) {
        snap.available_bytes = snap.total_bytes / 2ull;
    }
#endif
    if (snap.total_bytes == 0) {
        snap.total_bytes = 4096ull * 1024ull * 1024ull;
        snap.available_bytes = 2048ull * 1024ull * 1024ull;
    }
    return snap;
}

DiskSpaceSnapshot OsDiskSpaceProbeAdapter::query_space(const std::string& directory_path) const {
    const std::string dir = directory_path.empty() ? "." : directory_path;
    DiskSpaceSnapshot snap{};
#if defined(_WIN32)
    ULARGE_INTEGER avail{}, total{}, free_total{};
    if (!::GetDiskFreeSpaceExA(dir.c_str(), &avail, &total, &free_total)) {
        throw std::runtime_error("failed to query disk space for: " + dir);
    }
    snap.total_bytes = static_cast<std::uint64_t>(total.QuadPart);
    snap.available_bytes = static_cast<std::uint64_t>(avail.QuadPart);
#else
    struct statvfs st{};
    if (::statvfs(dir.c_str(), &st) != 0) {
        throw std::runtime_error("failed to query disk space for: " + dir);
    }
    const std::uint64_t unit = st.f_frsize > 0 ? static_cast<std::uint64_t>(st.f_frsize) : static_cast<std::uint64_t>(st.f_bsize);
    snap.total_bytes = static_cast<std::uint64_t>(st.f_blocks) * unit;
    snap.available_bytes = static_cast<std::uint64_t>(st.f_bavail) * unit;
#endif
    return snap;
}

namespace {

bool is_interactive_terminal() noexcept {
#if defined(_WIN32)
    return ::_isatty(::_fileno(stdin)) != 0;
#else
    if (::isatty(STDIN_FILENO)) return true;
    const int fd = ::open("/dev/tty", O_RDONLY | O_CLOEXEC);
    if (fd >= 0) {
        ::close(fd);
        return true;
    }
    return false;
#endif
}

bool read_tty_line(std::string& line) {
    line.clear();
#if defined(_WIN32)
    std::ifstream con("CONIN$");
    if (con.is_open() && std::getline(con, line)) return true;
    return static_cast<bool>(std::getline(std::cin, line));
#else
    std::ifstream tty("/dev/tty");
    if (tty.is_open() && std::getline(tty, line)) return true;
    if (::isatty(STDIN_FILENO) && std::getline(std::cin, line)) return true;
    return false;
#endif
}

}

UserFlushDecision ConsoleDiskDecisionAdapter::request_user_decision(const DiskFlushAlert& alert) {
    const double pct = alert.total_input_bytes > 0
        ? (100.0 * static_cast<double>(alert.processed_input_bytes) / static_cast<double>(alert.total_input_bytes))
        : 0.0;

    std::cerr << "\n[v4zip disk-governor] Low disk space threshold reached on '" << alert.target_directory << "'\n"
              << "  Progress so far          : " << format_human_bytes(alert.processed_input_bytes)
              << " / " << format_human_bytes(alert.total_input_bytes) << " (" << static_cast<int>(pct) << "%)\n"
              << "  Available disk space     : " << format_human_bytes(alert.available_bytes) << "\n"
              << "  Pending flush payload    : " << format_human_bytes(alert.pending_flush_bytes) << "\n"
              << "  Estimated remaining need : ~" << format_human_bytes(alert.estimated_remaining_bytes)
              << " (+ " << format_human_bytes(alert.safety_headroom_bytes) << " safety headroom)\n"
              << "  Recommended space to free: ~" << format_human_bytes(alert.recommended_cleanup_bytes) << "\n";

    if (non_interactive_ || !is_interactive_terminal()) {
        if (alert.is_hard_shortfall) {
            return UserFlushDecision::AbortOperation;
        }
        std::cerr << "  Non-interactive session detected: proceeding while pending flush still fits.\n";
        return UserFlushDecision::ProceedCurrentFlush;
    }

    for (;;) {
        if (alert.is_hard_shortfall) {
            std::cerr << "Action: [P]ause to clean up disk & re-check, or [A]bort operation? [P/A]: " << std::flush;
        } else {
            std::cerr << "Action: [P]ause to clean up disk, [C]ontinue flush anyway, or [A]bort? [P/C/A]: " << std::flush;
        }

        std::string ans;
        if (!read_tty_line(ans)) {
            return alert.is_hard_shortfall ? UserFlushDecision::AbortOperation : UserFlushDecision::ProceedCurrentFlush;
        }
        char ch = '\0';
        for (char c : ans) {
            if (!std::isspace(static_cast<unsigned char>(c))) {
                ch = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
                break;
            }
        }
        if (ch == 'A') {
            return UserFlushDecision::AbortOperation;
        }
        if (ch == 'C' && !alert.is_hard_shortfall) {
            return UserFlushDecision::ProceedCurrentFlush;
        }
        if (ch == 'P' || ch == '\0') {
            std::cerr << "  [PAUSED] Free ~" << format_human_bytes(alert.recommended_cleanup_bytes)
                      << " on '" << alert.target_directory
                      << "', then press ENTER to re-check space (or type 'A' + ENTER to abort): " << std::flush;
            std::string resume_line;
            if (!read_tty_line(resume_line)) {
                return UserFlushDecision::AbortOperation;
            }
            for (char c : resume_line) {
                if (!std::isspace(static_cast<unsigned char>(c))) {
                    if (std::toupper(static_cast<unsigned char>(c)) == 'A') {
                        return UserFlushDecision::AbortOperation;
                    }
                    break;
                }
            }
            return UserFlushDecision::RetryAfterCleanup;
        }
    }
}

}
