


















#include <cmath>
#include <stdexcept>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/modules.hpp"

namespace vactube {
namespace {

class CapacitanceL0 final : public PhysicsModule {
public:
    std::string name() const override { return "capacitance"; }

    std::vector<std::string> requires_keys() const override { return {}; }

    std::vector<std::string> provides_keys() const override { return {}; }

    bool has_analytic_jacobian() const override { return true; }

    void propagate_jacobian(const OperatingPoint& [[maybe_unused]] op,
                            const Result& [[maybe_unused]] res,
                            JacobianState& [[maybe_unused]] state) const override {
        
    }

    void configure(const DeviceConfig& cfg) override {
        if (cfg.geometry.cathode_area_m2 <= 0.0)
            throw std::domain_error("capacitance: cathode_area_m2 must be positive");
        if (cfg.geometry.d_cathode_grid_m <= 0.0)
            throw std::domain_error("capacitance: d_cathode_grid_m must be positive");
        if (cfg.geometry.d_grid_anode_m <= 0.0)
            throw std::domain_error("capacitance: d_grid_anode_m must be positive");
        A_ = cfg.geometry.cathode_area_m2;
        d_cg_ = cfg.geometry.d_cathode_grid_m;
        d_ga_ = cfg.geometry.d_grid_anode_m;
        d_ca_ = d_cg_ + d_ga_;
    }

    void evaluate(const OperatingPoint& [[maybe_unused]] op,
                  Result& res) const override {
        const double C_gk = constants::eps0 * A_ / d_cg_;
        const double C_ga = constants::eps0 * A_ / d_ga_;
        const double C_ak = constants::eps0 * A_ / d_ca_;

        const size_t n = res.i.size();
        res.c.assign(n, std::vector<double>(n, 0.0));

        
        if (n >= 3) {
            res.c[0][0] = C_gk + C_ak;
            res.c[0][1] = -C_gk;
            res.c[0][2] = -C_ak;
            res.c[1][0] = -C_gk;
            res.c[1][1] = C_gk + C_ga;
            res.c[1][2] = -C_ga;
            res.c[2][0] = -C_ak;
            res.c[2][1] = -C_ga;
            res.c[2][2] = C_ak + C_ga;
        }
    }

    double C_gk() const { return constants::eps0 * A_ / d_cg_; }
    double C_ga() const { return constants::eps0 * A_ / d_ga_; }
    double C_ak() const { return constants::eps0 * A_ / d_ca_; }

private:
    double A_ = 0.0, d_cg_ = 0.0, d_ga_ = 0.0, d_ca_ = 0.0;
};

}  

void register_capacitance(Registry& r) {
    r.add("capacitance", [] { return std::make_unique<CapacitanceL0>(); });
}

}  
