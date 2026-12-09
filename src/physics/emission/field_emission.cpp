#include "vactube/modules.hpp"
#include "vactube/device.hpp"
#include "vactube/constants.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vactube {

namespace {

class FieldEmission final : public PhysicsModule {
public:
    std::string name() const override { return "field_emission"; }
    std::vector<std::string> requires_keys() const override { return {"E_k_laplace"}; }
    std::vector<std::string> provides_keys() const override {
        return {"J_field_A_m2", "I_field_A"};
    }

    void configure(const DeviceConfig& cfg) override {
        alpha_ = cfg.params.count("field_emission_alpha")
            ? cfg.params.at("field_emission_alpha") : 0.0;
        beta_ = cfg.params.count("field_emission_beta")
            ? cfg.params.at("field_emission_beta") : 0.0;
        area_ = cfg.geometry.cathode_area_m2;
        work_function_eV_ = 0.0;
        for (const auto& electrode : cfg.electrodes) {
            if (electrode.role == Role::Cathode) {
                work_function_eV_ = electrode.material.work_function_eV;
                break;
            }
        }
    }

    void evaluate(const OperatingPoint& , Result& res) const override {
        double field = std::max(0.0, res.diagnostics.at("E_k_laplace"));
        double density = 0.0;
        if (alpha_ > 0.0 && beta_ > 0.0 &&
            work_function_eV_ > 0.0 && field > 0.0) {
            const double exponent = -beta_ * std::pow(work_function_eV_, 1.5) / field;
            if (exponent > -745.0) {
                density = alpha_ * field * field /
                          work_function_eV_ * std::exp(exponent);
            }
        }
        const double current = density * area_;
        res.diagnostics["J_field_A_m2"] = density;
        res.diagnostics["I_field_A"] = current;
    }

private:
    double alpha_ = 0.0;
    double beta_ = 0.0;
    double area_ = 0.0;
    double work_function_eV_ = 0.0;
};

}  

void register_field_emission(Registry& r) {
    r.add("field_emission", [] { return std::make_unique<FieldEmission>(); });
}

}  
