










#include <cmath>
#include <stdexcept>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/modules.hpp"

namespace vactube {
namespace {

class SpaceChargeL0 final : public PhysicsModule {
public:
    std::string name() const override { return "space_charge_l0"; }

    std::vector<std::string> requires_keys() const override {
        return {"I_sat", "mu", "V_eff"};
    }

    std::vector<std::string> provides_keys() const override {
        return {"I_cl", "I_k_unassigned"};
    }

    bool has_analytic_jacobian() const override { return true; }

    void propagate_jacobian(const OperatingPoint& [[maybe_unused]] op, const Result& res,
                            JacobianState& state) const override {
        const size_t n = state.n;
        auto it_v = res.diagnostics.find("V_eff");
        auto it_vs = res.diagnostics.find("V_eff_s");
        auto it_jac_v = state.jac_diagnostics.find("V_eff");
        auto it_jac_vs = state.jac_diagnostics.find("V_eff_s");
        auto it_isat = res.diagnostics.find("I_sat");
        auto it_jac_isat = state.jac_diagnostics.find("I_sat");

        
        auto& v_icl = state.jac_diagnostics["I_cl"];
        v_icl.assign(n, 0.0);
        if (it_v == res.diagnostics.end()) return;

        double veff = it_v->second;
        if (it_vs != res.diagnostics.end()) veff = it_vs->second;
        if (veff < 0.0) veff = 0.0;

        const double dIcl_dveff = (veff > 0.0) ? 1.5 * P_ * std::sqrt(veff) : 0.0;

        if (it_vs != res.diagnostics.end() && it_jac_vs != state.jac_diagnostics.end()
            && it_jac_vs->second.size() == n) {
            
            for (size_t j = 0; j < n; ++j)
                v_icl[j] = dIcl_dveff * it_jac_vs->second[j];
        } else if (it_jac_v != state.jac_diagnostics.end()
                   && it_jac_v->second.size() == n) {
            
            const double dveff_dVeff = (it_v->second > 0.0) ? 1.0 : 0.0;
            for (size_t j = 0; j < n; ++j)
                v_icl[j] = dIcl_dveff * dveff_dVeff * it_jac_v->second[j];
        }

        
        
        
        auto it_icl_val = res.diagnostics.find("I_cl");
        double icl = (it_icl_val != res.diagnostics.end()) ? it_icl_val->second
            : (P_ * std::pow(veff, 1.5));

        auto& v_ik = state.jac_diagnostics["I_k_unassigned"];
        v_ik.assign(n, 0.0);
        if (icl <= 0.0) {
            
            v_ik = v_icl;
            return;
        }

        bool have_sat = (it_isat != res.diagnostics.end() && it_isat->second > 0.0);
        if (!have_sat) {
            
            v_ik = v_icl;
            return;
        }

        const double I_sat = it_isat->second;
        const double r = icl / I_sat;
        const double rn = std::pow(r, n_);
        const double F = std::pow(1.0 + rn, -1.0 / n_);
        const double Fm1 = std::pow(1.0 + rn, -1.0 / n_ - 1.0);

        
        const double dI_dIcl = F - rn * Fm1;
        
        const double dI_dIsat = r * rn * Fm1;

        std::vector<double> v_isat(n, 0.0);
        if (it_jac_isat != state.jac_diagnostics.end() && it_jac_isat->second.size() == n)
            v_isat = it_jac_isat->second;

        for (size_t j = 0; j < n; ++j)
            v_ik[j] = dI_dIcl * v_icl[j] + dI_dIsat * v_isat[j];
    }

    void configure(const DeviceConfig& cfg) override {
        using namespace constants;
        auto find = [&](Role r) {
            for (size_t k = 0; k < cfg.electrodes.size(); ++k)
                if (cfg.electrodes[k].role == r) return static_cast<int>(k);
            return -1;
        };
        ig_ = find(Role::Grid);
        ia_ = find(Role::Anode);
        auto ip = cfg.params.find("perveance");
        if (ip != cfg.params.end()) {
            P_ = ip->second;
        } else {
            const double d = cfg.geometry.d_cathode_grid_m;
            P_ = (4.0 / 9.0) * eps0 * std::sqrt(2.0 * q / me) * cfg.geometry.cathode_area_m2 / (d * d);
        }
        auto isp = cfg.params.find("saturation_sharpness");
        n_ = (isp != cfg.params.end()) ? isp->second : 4.0;
    }

    void evaluate([[maybe_unused]] const OperatingPoint& op, Result& res) const override {
        auto it_mu = res.diagnostics.find("mu");
        auto it_v = res.diagnostics.find("V_eff");
        if (it_mu == res.diagnostics.end() || it_v == res.diagnostics.end())
            throw std::domain_error(
                "space_charge_l0: diagnostics keys mu and V_eff must be provided "
                "by electrostatics_l0 before this module");
        double veff = it_v->second;
        auto it_vs = res.diagnostics.find("V_eff_s");
        if (it_vs != res.diagnostics.end()) veff = it_vs->second;
        if (veff < 0.0) veff = 0.0;
        const double icl  = P_ * std::pow(veff, 1.5);

        double I = icl;
        auto it = res.diagnostics.find("I_sat");
        if (it != res.diagnostics.end() && icl > 0.0 && it->second > 0.0) {
            
            
            const double r = icl / it->second;
            I = icl * std::pow(1.0 + std::pow(r, n_), -1.0 / n_);
        }
        res.diagnostics["I_cl"] = icl;
        res.diagnostics["I_k_unassigned"] = I;
    }

private:
    int ig_ = -1, ia_ = -1;
    double P_ = 0.0;
    double n_ = 4.0;  
};

}  

void register_space_charge_l0(Registry& r) {
    r.add("space_charge_l0", [] { return std::make_unique<SpaceChargeL0>(); });
}

}  
