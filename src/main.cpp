#include "compute/motif_scanner_factory.hpp"
#include "detail/partition.hpp"
#include "governance/os_resource_adapters.hpp"
#include "io/archive_stream_pipeline.hpp"
#include "v4zip/governance/resource_governance.hpp"

#include <charconv>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr std::size_t kDefaultDecompressLimit = std::size_t{1} << 30;

void print_help() {
    std::cout
        << "v4zip " V4ZIP_VERSION " - exact FASTA/FASTQ compression\n"
        << "Usage: v4zip [fastq] compress INPUT OUTPUT [--profile max-compression|stream-optimized]\n"
        << "             [--split SIZE | --chunk-size SIZE] [--page-size SIZE]\n"
        << "             [--memory-limit SIZE] [--disk-swap] [--disk-headroom SIZE]\n"
        << "             [--non-interactive] [--verbose]\n"
        << "       v4zip [fastq] decompress INPUT OUTPUT [--max-output SIZE]\n"
        << "             [--disk-headroom SIZE] [--non-interactive] [--verbose]\n"
        << "       v4zip --help | --version\n"
        << "Profiles: max-compression (default, maximum ratio) or stream-optimized (fast low-RAM decode).\n"
        << "Default decompression limit: 1073741824 bytes (1 GiB; override with --max-output, e.g. 2T).\n"
        << "Memory & disk space are automatically governed across Unified Memory and discrete VRAM.\n"
        << "Existing outputs are never overwritten. Legacy archives require the old tool.\n";
}

v4zip::CompressionProfile parse_compression_profile(const std::string& text) {
    if (text == "max-compression") {
        return v4zip::CompressionProfile::MaxCompression;
    }
    if (text == "stream-optimized") {
        return v4zip::CompressionProfile::StreamOptimized;
    }
    throw std::runtime_error("invalid --profile value (expected max-compression or stream-optimized)");
}

const char* profile_label(v4zip::CompressionProfile profile) noexcept {
    return (profile == v4zip::CompressionProfile::StreamOptimized)
        ? "stream-optimized"
        : "max-compression";
}

std::size_t parse_nonnegative_size(const std::string& text, const char* flag) {
    if (text.empty()) {
        throw std::runtime_error(std::string(flag) + " requires a nonnegative byte size");
    }
    if (text == "0") return 0;
    const char back = text.back();
    if (back == 'K' || back == 'k' || back == 'M' || back == 'm' ||
        back == 'G' || back == 'g' || back == 'T' || back == 't') {
        return v4zip::detail::parse_byte_size(text, flag);
    }
    std::uint64_t value = 0;
    const auto res = std::from_chars(text.data(), text.data() + text.size(), value);
    if (res.ec != std::errc() || res.ptr != text.data() + text.size() ||
        value > std::numeric_limits<std::size_t>::max()) {
        throw std::runtime_error(std::string(flag) + " requires a nonnegative byte size");
    }
    return static_cast<std::size_t>(value);
}

const char* topology_label(v4zip::compute::MemoryTopology top) noexcept {
    switch (top) {
        case v4zip::compute::MemoryTopology::UnifiedHostDevice: return "unified-memory";
        case v4zip::compute::MemoryTopology::DiscreteDeviceVram: return "discrete-vram";
        default: return "host-ram";
    }
}

}

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--help") {
            print_help();
            return 0;
        }
        if (argc == 2 && std::string(argv[1]) == "--version") {
            std::cout << "v4zip " V4ZIP_VERSION "\n";
            return 0;
        }

        int arg = 1;
        bool fastq = false;
        bool verbose = false;
        bool non_interactive = false;
        bool limit_set = false;
        bool mem_limit_set = false;
        bool page_size_set = false;
        bool headroom_set = false;
        bool profile_set = false;

        v4zip::io::PipelineOptions options{};
        options.max_output_bytes = kDefaultDecompressLimit;
        std::uint64_t disk_headroom_bytes = 0;

        if (arg < argc && std::string(argv[arg]) == "fastq") {
            fastq = true;
            ++arg;
        }
        options.fastq = fastq;

        if (arg == argc) {
            throw std::runtime_error("expected compress or decompress; use --help");
        }
        const std::string command = argv[arg++];
        if (command != "compress" && command != "decompress") {
            throw std::runtime_error("unknown command; use --help");
        }

        std::vector<std::string> paths;
        bool parse_flags = true;
        for (; arg < argc; ++arg) {
            const std::string value = argv[arg];
            if (parse_flags && value == "--") {
                parse_flags = false;
            } else if (parse_flags && (value == "--verbose" || value == "-v")) {
                if (verbose) throw std::runtime_error("duplicate --verbose");
                verbose = true;
            } else if (parse_flags && value == "--non-interactive") {
                if (non_interactive) throw std::runtime_error("duplicate --non-interactive");
                non_interactive = true;
            } else if (parse_flags && value == "--profile") {
                if (profile_set || command != "compress" || ++arg == argc) {
                    throw std::runtime_error("invalid --profile usage");
                }
                options.profile = parse_compression_profile(argv[arg]);
                profile_set = true;
            } else if (parse_flags && value == "--max-output") {
                if (limit_set || command != "decompress" || ++arg == argc) {
                    throw std::runtime_error("invalid --max-output usage");
                }
                options.max_output_bytes = parse_nonnegative_size(argv[arg], "--max-output");
                limit_set = true;
            } else if (parse_flags && value == "--split") {
                if (options.split_size_bytes || command != "compress" || ++arg == argc) {
                    throw std::runtime_error("invalid --split usage");
                }
                options.split_size_bytes = v4zip::detail::parse_byte_size(argv[arg], "--split");
            } else if (parse_flags && value == "--chunk-size") {
                if (options.chunk_size_bytes || command != "compress" || ++arg == argc) {
                    throw std::runtime_error("invalid --chunk-size usage");
                }
                options.chunk_size_bytes = v4zip::detail::parse_byte_size(argv[arg], "--chunk-size");
            } else if (parse_flags && value == "--disk-swap") {
                if (options.disk_swap || command != "compress") {
                    throw std::runtime_error("invalid --disk-swap usage");
                }
                options.disk_swap = true;
            } else if (parse_flags && value == "--memory-limit") {
                if (mem_limit_set || command != "compress" || ++arg == argc) {
                    throw std::runtime_error("invalid --memory-limit usage");
                }
                options.memory_limit_bytes = v4zip::detail::parse_byte_size(argv[arg], "--memory-limit");
                mem_limit_set = true;
            } else if (parse_flags && value == "--page-size") {
                if (page_size_set || command != "compress" || ++arg == argc) {
                    throw std::runtime_error("invalid --page-size usage");
                }
                options.page_size_bytes = v4zip::detail::parse_byte_size(argv[arg], "--page-size");
                page_size_set = true;
            } else if (parse_flags && value == "--disk-headroom") {
                if (headroom_set || ++arg == argc) {
                    throw std::runtime_error("invalid --disk-headroom usage");
                }
                disk_headroom_bytes = parse_nonnegative_size(argv[arg], "--disk-headroom");
                headroom_set = true;
            } else if (parse_flags && !value.empty() && value[0] == '-') {
                throw std::runtime_error("unknown option: " + value);
            } else {
                paths.push_back(value);
            }
        }

        if (options.split_size_bytes && options.chunk_size_bytes) {
            throw std::runtime_error("--split and --chunk-size are mutually exclusive");
        }
        if (paths.size() != 2) {
            throw std::runtime_error("expected exactly INPUT and OUTPUT; use --help");
        }

        v4zip::governance::OsSystemMemoryAdapter memory_adapter;
        v4zip::governance::OsDiskSpaceProbeAdapter disk_probe;
        v4zip::governance::ConsoleDiskDecisionAdapter decision_adapter(non_interactive);
        v4zip::governance::DiskSpaceGovernor disk_governor(
            disk_probe, decision_adapter, disk_headroom_bytes, headroom_set);
        v4zip::io::ArchiveStreamPipeline pipeline(memory_adapter, disk_governor);

        const auto start = std::chrono::steady_clock::now();
        const auto stats = (command == "compress")
            ? pipeline.compress_file(paths[0], paths[1], options)
            : pipeline.decompress_file(paths[0], paths[1], options);

        if (verbose) {
            const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            const auto scanner = v4zip::compute::MotifScannerFactory::create_default();
            const auto prof = scanner->memory_profile();
            std::cerr << stats.input_bytes << " input bytes -> " << stats.output_bytes
                      << " output bytes (" << stats.frames_processed << " page"
                      << (stats.frames_processed == 1 ? "" : "s");
            if (command == "compress") {
                std::cerr << ", profile=" << profile_label(options.profile);
            }
            if (stats.page_cap_bytes > 0) {
                std::cerr << ", page_cap=" << v4zip::governance::format_human_bytes(stats.page_cap_bytes);
            }
            if (options.disk_swap) {
                std::cerr << ", disk_swap=on";
            }
            std::cerr << ", backend=" << scanner->backend_name()
                      << ", topology=" << topology_label(prof.topology)
                      << ") in " << elapsed << " seconds\n";
        }
        return 0;
    } catch (const v4zip::governance::OperationAbortedError& aborted) {
        std::cerr << "v4zip: " << aborted.what() << '\n';
        return 2;
    } catch (const std::exception& error) {
        std::cerr << "v4zip: " << error.what() << '\n';
        return 1;
    }
}
