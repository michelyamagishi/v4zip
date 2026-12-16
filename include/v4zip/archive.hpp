#pragma once

#include "v4zip/dna.hpp"
#include "v4zip/ontology/historical_sequence_port.hpp"
#include <cstddef>
#include <cstdint>

namespace v4zip::ontology {
class PersistentHomologyContext;
}

namespace v4zip {

struct ArchiveFrameHeaderInfo {
    unsigned version = 0;
    bool fastq = false;
    bool fasta_continuation = false;
    bool persistent_history = false;
    std::uint64_t original_bytes = 0;
    std::uint64_t compressed_frame_bytes = 0;
};

inline constexpr std::size_t kMaxArchiveHeaderBytes = 304;

Bytes compress_archive(const Bytes& input, bool fastq);
Bytes compress_archive_frame(
    const Bytes& input,
    bool fastq,
    bool fasta_continuation = false,
    bool low_memory_mode = false,
    ontology::PersistentHomologyContext* persistent_homology = nullptr);

ArchiveFrameHeaderInfo inspect_archive_frame_header(
    const std::uint8_t* data,
    std::size_t available_bytes);

Bytes decompress_archive_frame(
    const Bytes& frame,
    std::size_t max_output,
    ontology::HistoricalSequenceStorePort* history_store = nullptr);

Bytes decompress_archive(const Bytes& archive, std::size_t max_output);

}
