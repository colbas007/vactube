#include "vactube/device.hpp"
#include "vactube/modules.hpp"
#include "vactube/electrostatics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vactube {
namespace {

class ElectrostaticsPlanes final : public PhysicsModule {
public:
    std::string name() const override { return "electrostatics_planes"; }

    std::vector<std::string> provides_keys() const override {
        return {"mu", "V_eff", "V_g_eff", "E_k_laplace",
                "V_screen_eff", "V_suppressor_eff"};
    }

    void configure(const DeviceConfig& cfg) override {
        grid_index_ = find(cfg, Role::Grid);
        screen_index_ = find(cfg, Role::Screen);
        suppressor_index_ = find(cfg, Role::Suppressor);
        anode_index_ = find(cfg, Role::Anode);
        cathode_index_ = find(cfg, Role::Cathode);
        double d_cathode_grid = cfg.geometry.d_cathode_grid_m;
        double d_grid_anode = cfg.geometry.d_grid_anode_m;
        GridGeometry plane_grid = cfg.geometry.grid;
        if (!cfg.geometry.planes.empty()) {
            double cathode_x = 0.0;
            double grid_x = cathode_x;
            double anode_x = grid_x;
            for (const auto& plane : cfg.geometry.planes) {
                if (plane.electrode == "K") cathode_x = plane.x_m;
                if (plane.electrode == "G") {
                    grid_x = plane.x_m;
                    if (plane.grid.pitch_m > 0.0) plane_grid = plane.grid;
                }
                if (plane.electrode == "A") anode_x = plane.x_m;
            }
            d_cathode_grid = std::max(0.0, grid_x - cathode_x);
            d_grid_anode = std::max(0.0, anode_x - grid_x);
        }
        Geometry derived = cfg.geometry;
        derived.d_cathode_grid_m = d_cathode_grid;
        derived.d_grid_anode_m = d_grid_anode;
        derived.grid = plane_grid;
        mu_ = cfg.params.count("mu")
            ? cfg.params.at("mu")
            : amplification_factor_planar(derived);
        mu_screen_ = cfg.params.count("mu_screen") ? cfg.params.at("mu_screen") : mu_;
        mu_suppressor_ = cfg.params.count("mu_suppressor")
            ? cfg.params.at("mu_suppressor") : mu_;
        contact_potential_ = cfg.params.count("contact_potential_V")
            ? cfg.params.at("contact_potential_V") : 0.0;
        d_cg_ = d_cathode_grid;
        if (grid_index_ < 0 || anode_index_ < 0)
            throw std::domain_error("electrostatics_planes: grid and anode are required");
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        const double vg = grid_index_ >= 0
            ? op.v[static_cast<size_t>(grid_index_)] : 0.0;
        const double va = anode_index_ >= 0
            ? op.v[static_cast<size_t>(anode_index_)]: 0.0;
        const double veff = vg + contact_potential_ + va / mu_;

        double v_screen = 0.0;
        if (screen_index_ >= 0) {
            v_screen = op.v[static_cast<size_t>(screen_index_)];
            v_screen += va / mu_screen_;
        }
        double v_suppressor = 0.0;
        if (suppressor_index_ >= 0) {
            v_suppressor = op.v[static_cast<size_t>(suppressor_index_)];
            v_suppressor += va / mu_suppressor_;
        }

        res.diagnostics["mu"] = mu_;
        res.diagnostics["mu_screen"] = mu_screen_;
        res.diagnostics["mu_suppressor"] = mu_suppressor_;
        res.diagnostics["V_eff"] = veff;
        res.diagnostics["V_g_eff"] = vg + contact_potential_;
        res.diagnostics["V_screen_eff"] = v_screen;
        res.diagnostics["V_suppressor_eff"] = v_suppressor;
        res.diagnostics["E_k_laplace"] = d_cg_ > 0.0 ? veff / d_cg_ : 0.0;
    }

private:
    static int find(const DeviceConfig& cfg, Role role) {
        for (size_t i = 0; i < cfg.electrodes.size(); ++i)
            if (cfg.electrodes[i].role == role) return static_cast<int>(i);
        return -1;
    }

    int grid_index_ = -1;
    int screen_index_ = -1;
    int suppressor_index_ = -1;
    int anode_index_ = -1;
    int cathode_index_ = -1;
    double mu_ = 1.0;
    double mu_screen_ = 1.0;
    double mu_suppressor_ = 1.0;
    double contact_potential_ = 0.0;
    double d_cg_ = 1.0;
};

}  

void register_electrostatics_planes(Registry& r) {
    r.add("electrostatics_planes", [] {
        return std::make_unique<ElectrostaticsPlanes>();
    });
}

}  
