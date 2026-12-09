#include "vactube/device.hpp"
#include "vactube/modules.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vactube {
namespace {

class MultigridDistribution final : public PhysicsModule {
public:
    std::string name() const override { return "multigrid_distribution"; }

    std::vector<std::string> requires_keys() const override {
        return {"I_k_unassigned"};
    }

    std::vector<std::string> provides_keys() const override {
        return {"I_grid_electron", "I_screen_electron", "I_suppressor_electron",
                "I_anode_electron"};
    }

    void configure(const DeviceConfig& cfg) override {
        grid_index_ = find(cfg, Role::Grid);
        screen_index_ = find(cfg, Role::Screen);
        suppressor_index_ = find(cfg, Role::Suppressor);
        anode_index_ = find(cfg, Role::Anode);
        grid_fraction_ = cfg.params.count("grid_intercept_fraction")
            ? cfg.params.at("grid_intercept_fraction") : 0.0;
        screen_fraction_ = cfg.params.count("screen_intercept_fraction")
            ? cfg.params.at("screen_intercept_fraction") : 0.0;
        suppressor_fraction_ = cfg.params.count("suppressor_intercept_fraction")
            ? cfg.params.at("suppressor_intercept_fraction") : 0.0;
        gate_V_ = cfg.params.count("multigrid_gate_V")
            ? cfg.params.at("multigrid_gate_V") : 0.0;
        const double fractions[] = {
            grid_fraction_, screen_fraction_, suppressor_fraction_};
        for (double fraction : fractions) {
            if (!std::isfinite(fraction) || fraction < 0.0 || fraction > 1.0)
                throw std::invalid_argument(
                    "multigrid interception fractions must be finite and in [0, 1]");
        }
        if (grid_fraction_ + screen_fraction_ + suppressor_fraction_ > 1.0)
            throw std::invalid_argument(
                "multigrid interception fractions must sum to at most 1");
        if (!std::isfinite(gate_V_) ||
            (cfg.params.count("multigrid_gate_V") && gate_V_ <= 0.0) ||
            (grid_fraction_ + screen_fraction_ + suppressor_fraction_ > 0.0 &&
             gate_V_ <= 0.0))
            throw std::invalid_argument(
                "multigrid_gate_V must be finite and positive when configured interception is nonzero");
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        const double primary = std::max(0.0,
            res.diagnostics.count("I_k_unassigned")
                ? res.diagnostics.at("I_k_unassigned") : 0.0);

        auto sigmoid = [&](double voltage) {
            if (gate_V_ <= 0.0) return 0.0;
            const double x = voltage / gate_V_;
            if (x >= 0.0)
                return 1.0 / (1.0 + std::exp(-x));
            const double ex = std::exp(x);
            return ex / (1.0 + ex);
        };

        const double vg = grid_index_ >= 0
            ? op.v[static_cast<size_t>(grid_index_)] : 0.0;
        const double vs = screen_index_ >= 0
            ? op.v[static_cast<size_t>(screen_index_)] : 0.0;
        const double vsp = suppressor_index_ >= 0
            ? op.v[static_cast<size_t>(suppressor_index_)] : 0.0;

        const double ig = primary * grid_fraction_ * sigmoid(vg);
        const double is = primary * screen_fraction_ * sigmoid(vs);
        const double isp = primary * suppressor_fraction_ * sigmoid(vsp);
        const double ia = std::max(0.0, primary - ig - is - isp);

        res.diagnostics["I_grid_electron"] = ig;
        res.diagnostics["I_screen_electron"] = is;
        res.diagnostics["I_suppressor_electron"] = isp;
        res.diagnostics["I_anode_electron"] = ia;

        if (grid_index_ >= 0) res.i[static_cast<size_t>(grid_index_)] += ig;
        if (screen_index_ >= 0) res.i[static_cast<size_t>(screen_index_)] += is;
        if (suppressor_index_ >= 0) res.i[static_cast<size_t>(suppressor_index_)] += isp;
        if (anode_index_ >= 0) res.i[static_cast<size_t>(anode_index_)] += ia;

        res.diagnostics["I_k_unassigned"] = 0.0;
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
    double grid_fraction_ = 0.0;
    double screen_fraction_ = 0.0;
    double suppressor_fraction_ = 0.0;
    double gate_V_ = 0.1;
};

}  

void register_multigrid_distribution(Registry& r) {
    r.add("multigrid_distribution", [] {
        return std::make_unique<MultigridDistribution>();
    });
}

}  
