#pragma once
#include "detail/bytes.hpp"
#include "detail/dna_config.hpp"
#include "v4zip/compute/motif_alignment.hpp"
#include <cstddef>
#include <memory>

namespace v4zip::ontology {

class OntologicalDnaCodec {
    std::shared_ptr<const compute::MotifScannerPort> scanner_;

public:
    explicit OntologicalDnaCodec(std::shared_ptr<const compute::MotifScannerPort> scanner);

    Bytes encode(const Bytes& dna, const detail::DnaConfig& config) const;
    static Bytes decode(const Bytes& payload, std::size_t expected_dna);
};

}
