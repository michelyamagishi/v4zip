#pragma once
#include "v4zip/compute/motif_alignment.hpp"

namespace v4zip::compute {

class CudaMotifScannerAdapter final : public MotifScannerPort {
public:
    bool is_available() const noexcept;

    void evaluate_batch(
        const PackedDnaSequence& sequence,
        const std::vector<AlignmentCandidate>& candidates,
        std::vector<AlignmentSpanResult>& results) const override;

    const char* backend_name() const noexcept override { return "nvidia-cuda-popcll-gpu"; }
    AcceleratorMemoryProfile memory_profile() const noexcept override;
};

}
