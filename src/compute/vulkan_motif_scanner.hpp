#pragma once
#include "v4zip/compute/motif_alignment.hpp"
#include <memory>

namespace v4zip::compute {

class VulkanMotifScannerAdapter final : public MotifScannerPort {
    struct Impl;
    std::shared_ptr<Impl> impl_;

public:
    VulkanMotifScannerAdapter();
    bool is_available() const noexcept;

    void evaluate_batch(
        const PackedDnaSequence& sequence,
        const std::vector<AlignmentCandidate>& candidates,
        std::vector<AlignmentSpanResult>& results) const override;

    const char* backend_name() const noexcept override;
    AcceleratorMemoryProfile memory_profile() const noexcept override;
};

}
