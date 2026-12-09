#include "vactube/registry.hpp"
#include <stdexcept>
#include "vactube/modules.hpp"

namespace vactube {

Registry& Registry::instance() {
    static Registry r = [] {
        Registry x;
        register_thermionic_emission(x);
        register_electrostatics_l0(x);
        register_electrostatics_planes(x);
        register_schottky(x);
        register_field_emission(x);
        register_space_charge_l0(x);
        register_initial_velocity(x);
        register_poisson_2d(x);
        register_poisson_1d(x);
        register_space_charge_2d(x);
        register_grid_interception(x);
        register_multigrid_distribution(x);
        register_secondary_emission(x);
        register_thermal(x);
        register_capacitance(x);
        register_transit_time(x);
        register_noise(x);
        register_degradation(x);
        return x;
    }();
    return r;
}

void Registry::add(const std::string& name, Factory f) { factories_[name] = std::move(f); }

std::unique_ptr<PhysicsModule> Registry::create(const std::string& name) const {
    auto it = factories_.find(name);
    if (it == factories_.end()) throw std::invalid_argument("unknown physics module: " + name);
    return it->second();
}

std::vector<std::string> Registry::names() const {
    std::vector<std::string> out;
    for (auto& kv : factories_) out.push_back(kv.first);
    return out;
}

}  
