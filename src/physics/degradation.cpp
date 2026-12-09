#include "vactube/modules.hpp"
#include "vactube/device.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vactube {

namespace {

class DegradationL0 final : public PhysicsModule {
public:
    std::string name() const override { return "degradation"; }
    std::vector<std::string> provides_keys() const override {
        return {"work_function_delta_eV", "work_function_effective_eV"};
    }

    void configure(const DeviceConfig& cfg) override {
        delta_work_eV_ = cfg.params.count("degradation_delta_work_eV")
            ? cfg.params.at("degradation_delta_work_eV") : 0.0;
        tau_s_ = cfg.params.count("degradation_tau_s")
            ? cfg.params.at("degradation_tau_s") : 0.0;
        work_initial_eV_ = 0.0;
        for (const auto& electrode : cfg.electrodes) {
            if (electrode.role == Role::Cathode) {
                work_initial_eV_ = electrode.material.work_function_eV;
                break;
            }
        }
        auto initial = cfg.params.find("work_function_initial_eV");
        if (initial != cfg.params.end())
            work_initial_eV_ = initial->second;
        if (delta_work_eV_ != 0.0 && tau_s_ <= 0.0)
            throw std::invalid_argument(
                "degradation_tau_s must be positive when degradation_delta_work_eV is nonzero");
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        const double age = std::max(0.0, op.age_s);
        const double delta = tau_s_ > 0.0
            ? delta_work_eV_ * (1.0 - std::exp(-age / tau_s_))
            : delta_work_eV_;
        const double effective = work_initial_eV_ + delta;
        res.diagnostics["work_function_delta_eV"] = delta;
        res.diagnostics["work_function_effective_eV"] = effective;
    }

private:
    double delta_work_eV_ = 0.0;
    double tau_s_ = 1.0;
    double work_initial_eV_ = 0.0;
};

}  

void register_degradation(Registry& r) {
    r.add("degradation", [] { return std::make_unique<DegradationL0>(); });
}

}  
