#include "vactube/modules.hpp"
#include "vactube/device.hpp"
#include "vactube/constants.hpp"

#include <cmath>

namespace vactube {

namespace {

class TransitTimeL0 final : public PhysicsModule {
public:
    std::string name() const override { return "transit_time"; }
    std::vector<std::string> provides_keys() const override {
        return {"transit_time_s", "electron_velocity_m_s"};
    }

    void configure(const DeviceConfig& cfg) override {
        anode_index_ = -1;
        for (size_t i = 0; i < cfg.electrodes.size(); ++i)
            if (cfg.electrodes[i].role == Role::Anode) {
                anode_index_ = static_cast<int>(i);
                break;
            }
        distance_m_ = cfg.params.count("transit_distance_m")
            ? cfg.params.at("transit_distance_m")
            : cfg.geometry.d_cathode_anode_m();
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        const double va = anode_index_ >= 0
            ? std::max(0.0, op.v[static_cast<size_t>(anode_index_)])
            : 0.0;
        const double velocity = va > 0.0
            ? std::sqrt(2.0 * constants::q * va / constants::me)
            : 0.0;
        const double transit = distance_m_ > 0.0 && velocity > 0.0
            ? 3.0 * distance_m_ / velocity
            : 0.0;
        res.diagnostics["transit_time_s"] = transit;
        res.diagnostics["electron_velocity_m_s"] = velocity;
    }

private:
    int anode_index_ = -1;
    double distance_m_ = 0.0;
};

}  

void register_transit_time(Registry& r) {
    r.add("transit_time", [] { return std::make_unique<TransitTimeL0>(); });
}

}  
