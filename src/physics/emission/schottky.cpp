








#include <cmath>
#include <stdexcept>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/modules.hpp"

namespace vactube {
namespace {

class Schottky final : public PhysicsModule {
public:
    std::string name() const override { return "schottky"; }

    std::vector<std::string> requires_keys() const override { return {"E_k_laplace"}; }

    std::vector<std::string> provides_keys() const override { return {"dW_schottky_eV"}; }

    bool has_analytic_jacobian() const override { return true; }

    void propagate_jacobian(const OperatingPoint& [[maybe_unused]] op, const Result& res,
                            JacobianState& state) const override {
        auto it_e = res.diagnostics.find("E_k_laplace");
        auto it_de = state.jac_diagnostics.find("E_k_laplace");
        if (it_e == res.diagnostics.end() || it_de == state.jac_diagnostics.end()) return;
        const double E = std::max(it_e->second, 0.0);
        const double dW = std::sqrt(constants::q * E /
                                    (4.0 * constants::pi * constants::eps0));
        
        
        const double ddw_dE = (E > 0.0) ? dW / (2.0 * E) : 0.0;
        const size_t n = state.n;
        auto& v = state.jac_diagnostics["dW_schottky_eV"];
        v.assign(n, 0.0);
        for (size_t j = 0; j < n; ++j)
            v[j] = ddw_dE * it_de->second[j];
    }

    void evaluate([[maybe_unused]] const OperatingPoint& op, Result& res) const override {
        auto it = res.diagnostics.find("E_k_laplace");
        if (it == res.diagnostics.end())
            throw std::domain_error(
                "schottky: diagnostics key E_k_laplace must be provided "
                "by electrostatics_l0 before this module");
        const double E = std::max(it->second, 0.0);
        const double dW = std::sqrt(constants::q * E /
                                    (4.0 * constants::pi * constants::eps0));
        res.diagnostics["dW_schottky_eV"] = dW;
    }
};

}  

void register_schottky(Registry& r) {
    r.add("schottky", [] { return std::make_unique<Schottky>(); });
}

}  
