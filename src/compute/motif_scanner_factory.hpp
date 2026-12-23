#pragma once
#include "v4zip/compute/motif_alignment.hpp"
#include <memory>

namespace v4zip::compute {

class MotifScannerFactory {
public:
    static std::shared_ptr<const MotifScannerPort> create_default();
};

}
