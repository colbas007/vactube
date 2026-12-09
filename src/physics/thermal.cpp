



















#include <cmath>
#include <stdexcept>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/modules.hpp"

namespace vactube {
namespace {

class ThermalL0 final : public PhysicsModule {
public:
    std::string name() const override { return "thermal"; }

    std::vector<std::string> requires_keys() const override { return {}; }

    std::vector<std::string> provides_keys() const override {
        return {"T_k", "P_rad_W", "P_cool_W"};
    }

    bool has_analytic_jacobian() const override { return false; }

    void configure(const DeviceConfig& cfg) override {
        auto it_eps = cfg.params.find("cathode_emissivity");
        emissivity_ = (it_eps != cfg.params.end()) ? it_eps->second : 0.0;
        auto it_area = cfg.params.find("cathode_radiating_area_m2");
        radiating_area_ = (it_area != cfg.params.end()) ? it_area->second : 0.0;
        auto it_env = cfg.params.find("T_env_K");
        t_env_ = (it_env != cfg.params.end()) ? it_env->second : 300.0;
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        if (op.heater_power_W <= 0.0) {
            double T = op.cathode_temperature_K > 0.0
                           ? op.cathode_temperature_K
                           : t_cfg_;
            res.diagnostics["T_k"] = T;
            res.diagnostics["P_rad_W"] = 0.0;
            res.diagnostics["P_cool_W"] = 0.0;
            return;
        }

        const double P_h = op.heater_power_W;
        const double T_cfg = op.cathode_temperature_K > 0.0
                                 ? op.cathode_temperature_K
                                 : t_cfg_;

        double T = T_cfg;
        if (emissivity_ > 0.0 && radiating_area_ > 0.0) {
            const double denom = emissivity_ * constants::sigma * radiating_area_;
            const double t_env4 = t_env_ * t_env_ * t_env_ * t_env_;
            T = std::pow(P_h / denom + t_env4, 0.25);
        }

        double P_cool = 0.0;
        const double W_eV = work_function_eV_;
        const int max_iter = 5;
        for (int it = 0; it < max_iter; ++it) {
            if (emissivity_ > 0.0 && radiating_area_ > 0.0) {
                const double denom = emissivity_ * constants::sigma * radiating_area_;
                const double t_env4 = t_env_ * t_env_ * t_env_ * t_env_;
                T = std::pow((P_h - P_cool) / denom + t_env4, 0.25);
            }
            auto it_ik = res.diagnostics.find("I_k_unassigned");
            if (it_ik != res.diagnostics.end() && it_ik->second > 0.0) {
                P_cool = it_ik->second * (W_eV + 2.0 * constants::kB_eV * T);
            }
        }

        res.diagnostics["T_k"] = T;
        const double P_rad = emissivity_ * constants::sigma * radiating_area_ *
                             (std::pow(T, 4.0) - std::pow(t_env_, 4.0));
        res.diagnostics["P_rad_W"] = P_rad;
        res.diagnostics["P_cool_W"] = P_cool;
    }

    void set_work_function_eV(double W) { work_function_eV_ = W; }
    void set_cfg_temperature_K(double T) { t_cfg_ = T; }

private:
    double emissivity_ = 0.0;
    double radiating_area_ = 0.0;
    double t_env_ = 300.0;
    double work_function_eV_ = 0.0;
    double t_cfg_ = 0.0;
};

}  

void register_thermal(Registry& r) {
    r.add("thermal", [] { return std::make_unique<ThermalL0>(); });
}

}  
