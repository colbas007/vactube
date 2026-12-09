#include "vactube/modules.hpp"
#include "vactube/device.hpp"
#include <stdexcept>

namespace vactube {

namespace {

class SecondaryEmission final : public PhysicsModule {
public:
    std::string name() const override { return "secondary_emission"; }

    void configure(const DeviceConfig&) override {
        throw std::invalid_argument(
            "secondary_emission is unavailable until its model is verified "
            "against the original source");
    }

    void evaluate(const OperatingPoint&, Result&) const override {}
};

}  

void register_secondary_emission(Registry& r) {
    r.add("secondary_emission", [] { return std::make_unique<SecondaryEmission>(); });
}

}  
