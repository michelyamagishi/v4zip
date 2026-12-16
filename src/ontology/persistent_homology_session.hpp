#pragma once
#include "detail/bytes.hpp"
#include "detail/dna_config.hpp"
#include "ontology/global_sequence_view.hpp"
#include "ontology/motif_dictionary.hpp"
#include "v4zip/compute/motif_alignment.hpp"
#include "v4zip/ontology/historical_sequence_port.hpp"
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace v4zip::ontology {

class PersistentHomologyContext {
    static constexpr unsigned kGlobalSetBits = 21u;
    static constexpr std::size_t kGlobalTable16Size = std::size_t{1} << kGlobalSetBits;
    HistoricalSequenceStorePort& history_store_;
    std::shared_ptr<const compute::MotifScannerPort> scanner_;
    std::vector<GlobalFounderSet8> global_tbl16_;

public:
    PersistentHomologyContext(
        HistoricalSequenceStorePort& history_store,
        std::shared_ptr<const compute::MotifScannerPort> scanner);

    HistoricalSequenceStorePort& history_store() noexcept { return history_store_; }
    const HistoricalSequenceStorePort& history_store() const noexcept { return history_store_; }

    Bytes encode_page_ontological(const Bytes& dna, const detail::DnaConfig& config);
    void commit_page_bases(const Bytes& dna);

    static Bytes decode_page_ontological(
        const Bytes& payload,
        std::size_t expected_dna,
        const HistoricalSequenceStorePort* history_store);
};

}
