#pragma once

#include "v4zip/dna.hpp"
#include "v4zip/ontology/decoded_founder_store.hpp"
#include "v4zip/ontology/historical_sequence_port.hpp"
#include <cstddef>
#include <cstdint>
#include <memory>

namespace v4zip::ontology {
class PersistentHomologyContext;
}

namespace v4zip {

enum class CompressionProfile : std::uint8_t {
    MaxCompression = 0,
    StreamOptimized = 1
};

using DecodedFounderStore = ontology::DecodedFounderStore;

struct ArchiveFrameHeaderInfo {
    unsigned version = 0;
    bool fastq = false;
    bool fasta_continuation = false;
    bool persistent_history = false;
    std::uint64_t original_bytes = 0;
    std::uint64_t compressed_frame_bytes = 0;
    CompressionProfile profile = CompressionProfile::MaxCompression;
};

inline constexpr std::size_t kMaxArchiveHeaderBytes = 304;

class FounderEncodingSession {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    FounderEncodingSession(
        const Bytes& founder_input,
        bool fastq,
        bool fasta_continuation = false,
        CompressionProfile profile = CompressionProfile::MaxCompression);
    ~FounderEncodingSession();

    FounderEncodingSession(FounderEncodingSession&&) noexcept;
    FounderEncodingSession& operator=(FounderEncodingSession&&) noexcept;
    FounderEncodingSession(const FounderEncodingSession&) = delete;
    FounderEncodingSession& operator=(const FounderEncodingSession&) = delete;

    const Bytes& founder_frame() const noexcept;
    const DecodedFounderStore& founder_store() const noexcept;
    CompressionProfile profile() const noexcept;

    Bytes compress_delta_frame(
        const Bytes& delta_input,
        bool fastq,
        bool fasta_continuation = false,
        bool low_memory_mode = false) const;
};

Bytes compress_archive(
    const Bytes& input,
    bool fastq,
    CompressionProfile profile = CompressionProfile::MaxCompression);

Bytes compress_archive_frame(
    const Bytes& input,
    bool fastq,
    bool fasta_continuation = false,
    bool low_memory_mode = false,
    ontology::PersistentHomologyContext* persistent_homology = nullptr,
    CompressionProfile profile = CompressionProfile::MaxCompression);

ArchiveFrameHeaderInfo inspect_archive_frame_header(
    const std::uint8_t* data,
    std::size_t available_bytes);

Bytes extract_archive_frame_dna(
    const Bytes& frame,
    std::size_t max_output);

DecodedFounderStore build_decoded_founder_store(
    const Bytes& founder_frame,
    std::size_t max_output);

Bytes decompress_archive_frame(
    const Bytes& frame,
    std::size_t max_output,
    ontology::HistoricalSequenceStorePort* history_store = nullptr);

Bytes decompress_archive_frame_with_founder(
    const Bytes& frame,
    std::size_t max_output,
    const DecodedFounderStore& founder_store);

Bytes decompress_archive(const Bytes& archive, std::size_t max_output);

}
