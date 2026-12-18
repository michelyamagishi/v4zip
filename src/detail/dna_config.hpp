#pragma once
#include "v4zip/archive.hpp"
#include "v4zip/dna.hpp"
#include "v4zip/ontology/historical_sequence_port.hpp"

namespace v4zip::ontology {
class PersistentHomologyContext;
}

namespace v4zip::detail {
struct DnaConfig {
    unsigned format_version = 2;
    std::vector<std::size_t> record_boundaries;
    bool low_memory_mode = false;
    ontology::PersistentHomologyContext* persistent_homology = nullptr;
    ontology::HistoricalSequenceStorePort* history_store = nullptr;
    const ontology::HistoricalSequenceStorePort* read_only_history_store = nullptr;
    CompressionProfile profile = CompressionProfile::MaxCompression;
};
Bytes encode_dna(const Bytes&, const DnaConfig&);
Bytes decode_dna(const Bytes&, std::size_t, const DnaConfig&);
}
