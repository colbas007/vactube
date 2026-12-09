














#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/modules.hpp"

namespace vactube {
namespace {

class GridInterception final : public PhysicsModule {
public:
    std::string name() const override { return "grid_interception"; }

    std::vector<std::string> requires_keys() const override {
        return {"I_k_unassigned", "V_g_eff"};
    }

    std::vector<std::string> provides_keys() const override {
        return {"I_g_electron", "I_g_ion", "I_g_leak"};
    }

    bool has_analytic_jacobian() const override {
        return !trajectory_fraction_available_;
    }

    void propagate_jacobian([[maybe_unused]] const OperatingPoint& op,
                            const Result& res,
                            JacobianState& state) const override {
        const size_t n = state.n;
        auto it_ik = res.diagnostics.find("I_k_unassigned");
        auto it_vg = res.diagnostics.find("V_g_eff");
        if (it_ik == res.diagnostics.end() || it_vg == res.diagnostics.end())
            return;
        const double I_k = it_ik->second;
        const double V_g_eff = it_vg->second;

        const double x = V_g_eff / v_s_;
        const double sig = (x >= 0.0)
            ? 1.0 / (1.0 + std::exp(-x))
            : std::exp(x) / (1.0 + std::exp(x));

        auto& v_ik = state.jac_diagnostics["I_k_unassigned"];
        if (v_ik.size() != n) v_ik.assign(n, 0.0);

        
        
        const double dIge_dIk = f_geo_ * sig;
        const double dIge_dVge = I_k * f_geo_ * sig * (1.0 - sig) / v_s_;

        
        
        const double dIgi_dIk = -gas_ion_coefficient_;
        const double dIgl_dVg = grid_leak_S_;

        const double dIg_dIk = dIge_dIk + dIgi_dIk;
        const double dIg_dVge = dIge_dVge;
        const double dIg_dVg = dIgl_dVg;

        
        const double dIa_dIk = 1.0 - dIge_dIk;
        const double dIa_dVge = -dIge_dVge;

        
        auto& v_g = state.jac_diagnostics["grid_current"];
        auto& v_a = state.jac_diagnostics["anode_current_from_unassigned"];
        v_g.assign(n, 0.0);
        v_a.assign(n, 0.0);

        
        for (size_t j = 0; j < n; ++j) {
            const double dik = v_ik[j];
            v_g[j] += dIg_dIk * dik;
            v_a[j] += dIa_dIk * dik;
        }
        
        
        
        auto it_jac_vg = state.jac_diagnostics.find("V_g_eff");
        if (it_jac_vg != state.jac_diagnostics.end() && it_jac_vg->second.size() == n) {
            for (size_t j = 0; j < n; ++j) {
                v_g[j] += (dIg_dVge + dIg_dVg) * it_jac_vg->second[j];
                v_a[j] += dIa_dVge * it_jac_vg->second[j];
            }
        }

        
        for (size_t j = 0; j < n; ++j) {
            if (static_cast<size_t>(ig_) < state.dI.size())
                state.dI[static_cast<size_t>(ig_)][j] += v_g[j];
            if (static_cast<size_t>(ia_) < state.dI.size())
                state.dI[static_cast<size_t>(ia_)][j] += v_a[j];
        }

        
        
        v_ik.assign(n, 0.0);
    }

    void configure(const DeviceConfig& cfg) override {
        auto find = [&](Role r) -> int {
            for (size_t k = 0; k < cfg.electrodes.size(); ++k)
                if (cfg.electrodes[k].role == r) return static_cast<int>(k);
            return -1;
        };
        ig_ = find(Role::Grid);
        ia_ = find(Role::Anode);

        
        
        auto it_fg = cfg.params.find("f_geo");
        if (it_fg != cfg.params.end()) {
            f_geo_ = it_fg->second;
        } else {
            const double pitch = cfg.geometry.grid.pitch_m;
            const double rw = cfg.geometry.grid.wire_radius_m;
            f_geo_ = (pitch > 0.0 && rw > 0.0) ? (2.0 * rw / pitch) : 0.0;
        }

        auto it_vs = cfg.params.find("grid_gate_v_s_V");
        v_s_ = (it_vs != cfg.params.end()) ? it_vs->second : 0.1;

        auto it_gi = cfg.params.find("gas_ion_coefficient");
        gas_ion_coefficient_ = (it_gi != cfg.params.end()) ? it_gi->second : 0.0;

        auto it_gl = cfg.params.find("grid_leak_S");
        grid_leak_S_ = (it_gl != cfg.params.end()) ? it_gl->second : 0.0;
        trajectory_fraction_available_ =
            std::find(cfg.modules.begin(), cfg.modules.end(),
                      "space_charge_2d") != cfg.modules.end();
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        auto it_ik = res.diagnostics.find("I_k_unassigned");
        auto it_vg = res.diagnostics.find("V_g_eff");
        if (it_ik == res.diagnostics.end())
            throw std::domain_error(
                "grid_interception: diagnostics key I_k_unassigned must be "
                "provided by space_charge_l0 before this module");
        if (it_vg == res.diagnostics.end())
            throw std::domain_error(
                "grid_interception: diagnostics key V_g_eff must be provided "
                "by electrostatics_l0 before this module");

        const double I_k = it_ik->second;
        const double V_g_eff = it_vg->second;
        const double V_g = (ig_ >= 0 && static_cast<size_t>(ig_) < op.v.size())
            ? op.v[static_cast<size_t>(ig_)]
            : 0.0;

        
        const double x = V_g_eff / v_s_;
        const double sigma = (x >= 0.0)
            ? 1.0 / (1.0 + std::exp(-x))
            : std::exp(x) / (1.0 + std::exp(x));

        double interception_fraction = f_geo_ * sigma;
        const auto trajectory_fraction =
            res.diagnostics.find("poisson_2d_grid_intercept_fraction");
        if (trajectory_fraction != res.diagnostics.end()) {
            interception_fraction = trajectory_fraction->second;
            if (!std::isfinite(interception_fraction) ||
                interception_fraction < 0.0 ||
                interception_fraction > 1.0) {
                throw std::domain_error(
                    "grid_interception: trajectory interception fraction must be in [0, 1]");
            }
        }
        const double I_g_electron = I_k * interception_fraction;
        const double I_g_ion = -gas_ion_coefficient_ * I_k;
        const double I_g_leak = grid_leak_S_ * V_g;

        const double I_g_total = I_g_electron + I_g_ion + I_g_leak;
        const double I_a = I_k - I_g_electron;  

        if (ig_ >= 0) res.i[static_cast<size_t>(ig_)] += I_g_total;
        if (ia_ >= 0) res.i[static_cast<size_t>(ia_)] += I_a;

        res.diagnostics["I_g_electron"] = I_g_electron;
        res.diagnostics["I_g_ion"] = I_g_ion;
        res.diagnostics["I_g_leak"] = I_g_leak;

        
        res.diagnostics["I_k_unassigned"] = 0.0;
    }

private:
    int ig_ = -1, ia_ = -1;
    double f_geo_ = 0.0;
    double v_s_ = 0.1;
    double gas_ion_coefficient_ = 0.0;
    double grid_leak_S_ = 0.0;
    bool trajectory_fraction_available_ = false;
};

}  

void register_grid_interception(Registry& r) {
    r.add("grid_interception", [] { return std::make_unique<GridInterception>(); });
}

}  
