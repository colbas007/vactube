



#include <algorithm>
#include <cmath>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/modules.hpp"

namespace vactube {
namespace {

class ThermionicEmission final : public PhysicsModule {
public:
    std::string name() const override { return "thermionic_emission"; }

    std::vector<std::string> requires_keys() const override {
        return degradation_enabled_ ? std::vector<std::string>{"work_function_effective_eV"}
                                    : std::vector<std::string>{};
    }

    std::vector<std::string> provides_keys() const override { return {"J_sat", "I_sat"}; }

    bool has_analytic_jacobian() const override { return true; }

    void propagate_jacobian(const OperatingPoint& op, const Result& res,
                            JacobianState& state) const override {
        const size_t n = state.n;
        auto& v = state.jac_diagnostics["I_sat"];
        v.assign(n, 0.0);
        const double T = op.cathode_temperature_K > 0.0 ? op.cathode_temperature_K : T_cfg_;
        if (T <= 0.0) return;
        
        
        const auto it_degraded = res.diagnostics.find("work_function_effective_eV");
        const double W = it_degraded != res.diagnostics.end() ? it_degraded->second : W_;
        auto it_dw = res.diagnostics.find("dW_schottky_eV");
        const double dW = (it_dw != res.diagnostics.end()) ? it_dw->second : 0.0;
        const double W_eff = W - dW;
        const double I_sat = lambda_ * constants::A0 * T * T * std::exp(-W_eff / (constants::kB_eV * T)) * area_;
        
        
        const double dIsat_ddW = I_sat / (constants::kB_eV * T);
        auto it_jac_dw = state.jac_diagnostics.find("dW_schottky_eV");
        if (it_jac_dw != state.jac_diagnostics.end() && it_jac_dw->second.size() == n) {
            for (size_t j = 0; j < n; ++j)
                v[j] = dIsat_ddW * it_jac_dw->second[j];
        }
        
    }

    void configure(const DeviceConfig& cfg) override {
        area_ = cfg.geometry.cathode_area_m2;
        T_cfg_ = cfg.cathode_temperature_K;
        degradation_enabled_ =
            std::find(cfg.modules.begin(), cfg.modules.end(), "degradation") != cfg.modules.end();
        for (auto& e : cfg.electrodes)
            if (e.role == Role::Cathode) { W_ = e.material.work_function_eV; lambda_ = e.material.richardson_lambda; }
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        const double T = op.cathode_temperature_K;
        double W = W_;
        auto it_degraded = res.diagnostics.find("work_function_effective_eV");
        if (it_degraded != res.diagnostics.end())
            W = it_degraded->second;
        auto it = res.diagnostics.find("dW_schottky_eV");
        if (it != res.diagnostics.end() && it->second > 0.0)
            W -= it->second;
        const double J = lambda_ * constants::A0 * T * T * std::exp(-W / (constants::kB_eV * T));
        res.diagnostics["J_sat"] = J;          
        res.diagnostics["I_sat"] = J * area_;  
    }

private:
    double area_ = 0.0, W_ = 2.0, lambda_ = 1.0, T_cfg_ = 0.0;
    bool degradation_enabled_ = false;
};

}  

void register_thermionic_emission(Registry& r) {
    r.add("thermionic_emission", [] { return std::make_unique<ThermionicEmission>(); });
}

}  
