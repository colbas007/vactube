#include "vactube/device.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>
#include "vactube/registry.hpp"

namespace vactube {

void DeviceConfig::validate() const {
    if (cathode_temperature_K <= 0.0)
        throw std::invalid_argument("cathode_temperature_K must be positive");
    if (geometry.cathode_area_m2 <= 0.0)
        throw std::invalid_argument("cathode_area_m2 must be positive");
    if (geometry.planes.empty()) {
        if (geometry.d_cathode_grid_m <= 0.0)
            throw std::invalid_argument("d_cathode_grid_m must be positive");
        if (geometry.d_grid_anode_m <= 0.0)
            throw std::invalid_argument("d_grid_anode_m must be positive");
    } else {
        if (geometry.planes.size() < 2)
            throw std::invalid_argument("planes must contain at least two electrodes");
    }
    if (geometry.grid.pitch_m > 0.0 && geometry.grid.wire_radius_m > 0.0 &&
        geometry.grid.pitch_m <= 2.0 * geometry.grid.wire_radius_m) {
        throw std::invalid_argument(
            "grid pitch_m must be greater than 2 * wire_radius_m");
    }

    int n_cathode = 0, n_anode = 0;
    for (const auto& e : electrodes) {
        if (e.role == Role::Cathode) ++n_cathode;
        if (e.role == Role::Anode) ++n_anode;
    }
    if (n_cathode != 1)
        throw std::invalid_argument("device must have exactly one cathode");
    if (n_anode < 1)
        throw std::invalid_argument("device must have at least one anode");

    for (size_t a = 0; a < electrodes.size(); ++a)
        for (size_t b = a + 1; b < electrodes.size(); ++b)
            if (electrodes[a].name == electrodes[b].name)
                throw std::invalid_argument("duplicate electrode name: " + electrodes[a].name);

    if (!geometry.planes.empty()) {
        double previous_x = -1.0;
        for (const auto& plane : geometry.planes) {
            if (plane.x_m < 0.0)
                throw std::invalid_argument("plane x_m must be non-negative");
            if (plane.x_m <= previous_x)
                throw std::invalid_argument("planes must be strictly ordered by x_m");
            previous_x = plane.x_m;
            bool electrode_exists = false;
            for (const auto& electrode : electrodes)
                if (electrode.name == plane.electrode) electrode_exists = true;
            if (!electrode_exists)
                throw std::invalid_argument("plane references unknown electrode: " + plane.electrode);
        }
    }

    const auto known = Registry::instance().names();
    for (const auto& m : modules)
        if (std::find(known.begin(), known.end(), m) == known.end())
            throw std::invalid_argument("unknown physics module: " + m);
}

Device::Device(DeviceConfig cfg) {
    cfg.validate();
    cfg_ = std::move(cfg);

    
    
    
    std::set<std::string> provided;
    provided.insert("T_k");

    for (auto& m : cfg_.modules) {
        auto mod = Registry::instance().create(m);
        mod->configure(cfg_);

        for (const auto& key : mod->requires_keys()) {
            if (!provided.count(key)) {
                throw std::invalid_argument(
                    "module \"" + m + "\" requires diagnostics key \"" + key +
                    "\", which is not provided by any module earlier in the chain");
            }
        }
        for (const auto& key : mod->provides_keys()) provided.insert(key);

        if (mod->name() == "grid_interception") has_grid_interception_ = true;
        modules_.push_back(std::move(mod));
    }
}

int Device::electrode_index(const std::string& name) const {
    for (size_t k = 0; k < cfg_.electrodes.size(); ++k)
        if (cfg_.electrodes[k].name == name) return static_cast<int>(k);
    return -1;
}

int Device::electrode_index(Role role) const {
    for (size_t k = 0; k < cfg_.electrodes.size(); ++k)
        if (cfg_.electrodes[k].role == role) return static_cast<int>(k);
    return -1;
}

double Result::current(const std::string& name) const {
    for (size_t k = 0; k < electrode_names.size(); ++k)
        if (electrode_names[k] == name) return i[k];
    throw std::out_of_range("electrode \"" + name + "\" not found");
}

OperatingPoint Device::make_op(const std::map<std::string, double>& voltages) const {
    OperatingPoint op;
    op.v.assign(cfg_.electrodes.size(), 0.0);
    for (const auto& [name, value] : voltages) {
        int idx = electrode_index(name);
        if (idx < 0) throw std::invalid_argument("unknown electrode: " + name);
        op.v[static_cast<size_t>(idx)] = value;
    }
    return op;
}

double Device::current(const Result& res, const std::string& name) const {
    return res.current(name);
}

Result Device::evaluate(const OperatingPoint& op) const {
    if (op.v.size() != cfg_.electrodes.size())
        throw std::invalid_argument("OperatingPoint size != number of electrodes");
    OperatingPoint o = op;
    if (o.cathode_temperature_K <= 0.0) o.cathode_temperature_K = cfg_.cathode_temperature_K;

    Result res;
    res.i.assign(cfg_.electrodes.size(), 0.0);
    res.electrode_names.reserve(cfg_.electrodes.size());
    for (const auto& e : cfg_.electrodes) res.electrode_names.push_back(e.name);
    for (auto& m : modules_) m->evaluate(o, res);

    
    
    
    auto it_unassigned = res.diagnostics.find("I_k_unassigned");
    if (it_unassigned != res.diagnostics.end() && !has_grid_interception_) {
        const int ia = electrode_index(Role::Anode);
        if (ia >= 0) res.i[static_cast<size_t>(ia)] += it_unassigned->second;
    }

    
    const int ik = electrode_index(Role::Cathode);
    double s = 0.0;
    for (size_t k = 0; k < res.i.size(); ++k)
        if (static_cast<int>(k) != ik) s += res.i[k];
    res.i[ik] = -s;
    return res;
}

std::vector<std::vector<double>> Device::capacitance_matrix(const OperatingPoint& op) const {
    return evaluate(op).c;
}

std::string Device::jacobian_method() const {
    for (auto& m : modules_)
        if (!m->has_analytic_jacobian()) return "fd";
    return "analytic";
}

Jacobian Device::jacobian_fd(const OperatingPoint& op, double h) const {
    const size_t n = cfg_.electrodes.size();
    Jacobian J(n, std::vector<double>(n, 0.0));
    for (size_t j = 0; j < n; ++j) {
        OperatingPoint a = op, b = op;
        a.v[j] += h;
        b.v[j] -= h;
        auto ra = evaluate(a), rb = evaluate(b);
        for (size_t i = 0; i < n; ++i) J[i][j] = (ra.i[i] - rb.i[i]) / (2.0 * h);
    }
    return J;
}

Jacobian Device::jacobian_analytic(const OperatingPoint& op) const {
    const size_t n = cfg_.electrodes.size();
    Jacobian J(n, std::vector<double>(n, 0.0));

    Result res;
    res.i.assign(n, 0.0);
    res.electrode_names.reserve(cfg_.electrodes.size());
    for (const auto& e : cfg_.electrodes) res.electrode_names.push_back(e.name);

    JacobianState state(n);

    for (auto& m : modules_) {
        m->propagate_jacobian(op, res, state);
        m->evaluate(op, res);
    }

    
    J = state.dI;

    
    
    auto it = res.diagnostics.find("I_k_unassigned");
    if (it != res.diagnostics.end() && it->second > 0.0) {
        int ia = electrode_index(Role::Anode);
        if (ia >= 0) {
            res.i[static_cast<size_t>(ia)] += it->second;
            auto dit = state.jac_diagnostics.find("I_k_unassigned");
            if (dit != state.jac_diagnostics.end() && dit->second.size() == n) {
                for (size_t j = 0; j < n; ++j)
                    J[static_cast<size_t>(ia)][j] += dit->second[j];
            }
        }
    }

    
    const int ik = electrode_index(Role::Cathode);
    if (ik >= 0) {
        for (size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (size_t i = 0; i < n; ++i)
                if (static_cast<int>(i) != ik) s += J[i][j];
            J[static_cast<size_t>(ik)][j] = -s;
        }
        
        for (size_t i = 0; i < n; ++i) J[i][static_cast<size_t>(ik)] = 0.0;
    }

    return J;
}

Jacobian Device::jacobian(const OperatingPoint& op, double h) const {
    if (jacobian_method() == "analytic")
        return jacobian_analytic(op);
    return jacobian_fd(op, h);
}

}  
