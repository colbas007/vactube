







#include <cmath>
#include <stdexcept>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/electrostatics.hpp"
#include "vactube/modules.hpp"

namespace vactube {
namespace {

class ElectrostaticsL0 final : public PhysicsModule {
public:
    std::string name() const override { return "electrostatics_l0"; }

    std::vector<std::string> requires_keys() const override { return {}; }

    std::vector<std::string> provides_keys() const override {
        return {"mu", "V_eff", "V_g_eff", "E_k_laplace"};
    }

    bool has_analytic_jacobian() const override { return true; }

    void propagate_jacobian([[maybe_unused]] const OperatingPoint& op,
                            [[maybe_unused]] const Result& res,
                            JacobianState& state) const override {
        if (ig_ < 0 || ia_ < 0) return;
        const size_t n = state.n;
        auto set_key = [&](const std::string& key, double dg, double da) {
            auto& v = state.jac_diagnostics[key];
            v.assign(n, 0.0);
            if (static_cast<size_t>(ig_) < n) v[static_cast<size_t>(ig_)] = dg;
            if (static_cast<size_t>(ia_) < n) v[static_cast<size_t>(ia_)] = da;
        };
        
        set_key("V_eff", 1.0, 1.0 / mu_);
        
        set_key("V_g_eff", 1.0, 0.0);
        
        set_key("E_k_laplace", 1.0 / d_cg_, 1.0 / (mu_ * d_cg_));
    }

    void configure(const DeviceConfig& cfg) override {
        auto find = [&](Role r) -> int {
            for (size_t k = 0; k < cfg.electrodes.size(); ++k)
                if (cfg.electrodes[k].role == r) return static_cast<int>(k);
            return -1;
        };
        ig_ = find(Role::Grid);
        ia_ = find(Role::Anode);
        auto it = cfg.params.find("mu");
        mu_ = (it != cfg.params.end()) ? it->second : amplification_factor_planar(cfg.geometry);
        auto icp = cfg.params.find("contact_potential_V");
        contact_potential_ = (icp != cfg.params.end()) ? icp->second : 0.0;
        d_cg_ = cfg.geometry.d_cathode_grid_m;
        if (d_cg_ <= 0.0)
            throw std::domain_error("electrostatics_l0: d_cathode_grid_m must be positive");
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        if (ig_ < 0 || ia_ < 0)
            throw std::domain_error("electrostatics_l0: device needs a grid and an anode");
        const double veff = op.v[ig_] + contact_potential_ + op.v[ia_] / mu_;
        res.diagnostics["mu"] = mu_;
        res.diagnostics["V_eff"] = veff;
        res.diagnostics["V_g_eff"] = op.v[ig_] + contact_potential_;
        res.diagnostics["E_k_laplace"] = veff / d_cg_;
    }

private:
    int ig_ = -1, ia_ = -1;
    double mu_ = 1.0, contact_potential_ = 0.0, d_cg_ = 1.0;
};

}  

void register_electrostatics_l0(Registry& r) {
    r.add("electrostatics_l0", [] { return std::make_unique<ElectrostaticsL0>(); });
}

}  
