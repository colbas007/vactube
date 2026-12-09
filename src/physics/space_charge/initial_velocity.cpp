











#include <cmath>
#include <stdexcept>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/modules.hpp"

namespace vactube {
namespace {

class InitialVelocity final : public PhysicsModule {
public:
    std::string name() const override { return "initial_velocity"; }

    std::vector<std::string> requires_keys() const override {
        return {"V_eff"};
    }

    std::vector<std::string> provides_keys() const override {
        return {"V_eff_s"};
    }

    bool has_analytic_jacobian() const override { return true; }

    void propagate_jacobian(const OperatingPoint& [[maybe_unused]] op, const Result& res,
                            JacobianState& state) const override {
        auto it_v = res.diagnostics.find("V_eff");
        auto it_jac_v = state.jac_diagnostics.find("V_eff");
        if (it_v == res.diagnostics.end() || it_jac_v == state.jac_diagnostics.end()) return;
        const size_t n = state.n;
        const double T = op.cathode_temperature_K > 0.0
                             ? op.cathode_temperature_K
                             : T_cfg_;
        const double s = 1.5 * constants::kB_eV * T;
        const double x = it_v->second / s;
        
        const double sig = (x >= 0.0)
            ? 1.0 / (1.0 + std::exp(-x))
            : std::exp(x) / (1.0 + std::exp(x));
        auto& v = state.jac_diagnostics["V_eff_s"];
        v.assign(n, 0.0);
        for (size_t j = 0; j < n; ++j)
            v[j] = sig * it_jac_v->second[j];
    }

    void configure(const DeviceConfig& cfg) override {
        T_cfg_ = cfg.cathode_temperature_K;
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        auto it_v = res.diagnostics.find("V_eff");
        if (it_v == res.diagnostics.end())
            throw std::domain_error(
                "initial_velocity: diagnostics key V_eff must be provided "
                "by electrostatics_l0 before this module");
        
        
        const double T = op.cathode_temperature_K > 0.0
                             ? op.cathode_temperature_K
                             : T_cfg_;
        const double s = 1.5 * constants::kB_eV * T;
        const double x = it_v->second / s;
        
        const double f = (x > 0.0) ? x + std::log1p(std::exp(-x))
                                   : std::log1p(std::exp(x));
        res.diagnostics["V_eff_s"] = s * f;
    }

private:
    double T_cfg_ = 0.0;
};

}  

void register_initial_velocity(Registry& r) {
    r.add("initial_velocity",
          [] { return std::make_unique<InitialVelocity>(); });
}
}  
