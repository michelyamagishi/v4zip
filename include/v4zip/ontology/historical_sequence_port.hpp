#pragma once
#include <cstddef>
#include <cstdint>

namespace v4zip::ontology {

class HistoricalSequenceStorePort {
public:
    virtual ~HistoricalSequenceStorePort() = default;
    virtual std::uint64_t total_bases() const noexcept = 0;
    virtual void append_bases(const std::uint8_t* bases, std::size_t count) = 0;
    virtual std::uint8_t get_base(std::uint64_t global_pos) const = 0;
    virtual std::uint64_t slice32_forward(std::uint64_t global_pos, unsigned valid_bases) const = 0;
    virtual std::uint64_t slice32_reverse(std::uint64_t global_last_pos, unsigned valid_bases) const = 0;
};

}
