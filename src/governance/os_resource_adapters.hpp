#pragma once
#include "v4zip/governance/resource_governance.hpp"

namespace v4zip::governance {

class OsSystemMemoryAdapter final : public SystemMemoryPort {
public:
    HostMemorySnapshot query_host_memory() const noexcept override;
};

class OsDiskSpaceProbeAdapter final : public DiskSpaceProbePort {
public:
    DiskSpaceSnapshot query_space(const std::string& directory_path) const override;
};

class ConsoleDiskDecisionAdapter final : public DiskSpaceDecisionPort {
    bool non_interactive_ = false;

public:
    explicit ConsoleDiskDecisionAdapter(bool non_interactive = false) noexcept
        : non_interactive_(non_interactive) {}

    UserFlushDecision request_user_decision(const DiskFlushAlert& alert) override;
};

}
