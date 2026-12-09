#include "vactube/modules.hpp"
#include "vactube/device.hpp"
#include "vactube/constants.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vactube {

namespace {

class NoiseL0 final : public PhysicsModule {
public:
    std::string name() const override { return "noise"; }
    std::vector<std::string> provides_keys() const override {
        return {"S_i_shot_A2_Hz", "S_i_flicker_A2_Hz", "equivalent_input_resistance_Ohm"};
    }

    void configure(const DeviceConfig& cfg) override {
        gamma2_ = cfg.params.count("noise_gamma2") ? cfg.params.at("noise_gamma2") : 1.0;
        flicker_k_ = cfg.params.count("flicker_coefficient") ? cfg.params.at("flicker_coefficient") : 0.0;
        flicker_alpha_ = cfg.params.count("flicker_alpha") ? cfg.params.at("flicker_alpha") : 1.0;
        flicker_frequency_Hz_ = cfg.params.count("flicker_frequency_Hz")
            ? cfg.params.at("flicker_frequency_Hz") : 1.0;
        if (!std::isfinite(gamma2_) || gamma2_ < 0.0)
            throw std::invalid_argument("noise_gamma2 must be finite and non-negative");
        if (!std::isfinite(flicker_k_) || flicker_k_ < 0.0)
            throw std::invalid_argument(
                "flicker_coefficient must be finite and non-negative");
        if (!std::isfinite(flicker_alpha_) || flicker_alpha_ < 0.0)
            throw std::invalid_argument("flicker_alpha must be finite and non-negative");
        if (!std::isfinite(flicker_frequency_Hz_) || flicker_frequency_Hz_ <= 0.0)
            throw std::invalid_argument(
                "flicker_frequency_Hz must be finite and positive");
        anode_index_ = -1;
        for (size_t i = 0; i < cfg.electrodes.size(); ++i)
            if (cfg.electrodes[i].role == Role::Anode) {
                anode_index_ = static_cast<int>(i);
                break;
            }
    }

    void evaluate(const OperatingPoint& , Result& res) const override {
        double current = 0.0;
        auto unassigned = res.diagnostics.find("I_k_unassigned");
        if (unassigned != res.diagnostics.end())
            current = std::max(0.0, unassigned->second);
        else if (anode_index_ >= 0)
            current = std::max(0.0, res.i[static_cast<size_t>(anode_index_)]);
        const double shot = 2.0 * constants::q * current * gamma2_;
        const double flicker = flicker_k_ > 0.0
            ? flicker_k_ * current * std::pow(flicker_frequency_Hz_, -flicker_alpha_)
            : 0.0;
        double equivalent = 0.0;
        if (shot > 0.0) {
            
            equivalent = 0.0;
        }
        res.diagnostics["S_i_shot_A2_Hz"] = shot;
        res.diagnostics["S_i_flicker_A2_Hz"] = flicker;
        res.diagnostics["equivalent_input_resistance_Ohm"] = equivalent;
    }

private:
    double gamma2_ = 1.0;
    double flicker_k_ = 0.0;
    double flicker_alpha_ = 1.0;
    double flicker_frequency_Hz_ = 1.0;
    int anode_index_ = -1;
};

}  

void register_noise(Registry& r) {
    r.add("noise", [] { return std::make_unique<NoiseL0>(); });
}

}  
