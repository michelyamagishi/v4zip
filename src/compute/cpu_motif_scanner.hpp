#pragma once
#include "v4zip/compute/motif_alignment.hpp"

namespace v4zip::compute {

class CpuMotifScannerAdapter final : public MotifScannerPort {
public:
    void evaluate_batch(
        const PackedDnaSequence& sequence,
        const std::vector<AlignmentCandidate>& candidates,
        std::vector<AlignmentSpanResult>& results) const override;

    const char* backend_name() const noexcept override { return "cpu-bitparallel-64"; }
};

AlignmentSpanResult evaluate_single_candidate_cpu(
    const PackedDnaSequence& sequence,
    const AlignmentCandidate& candidate) noexcept;

}
