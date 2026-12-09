#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/modules.hpp"
#include "vactube/numerics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vactube {
namespace {

struct PoissonTrial {
    std::vector<double> phi;
    double cathode_field_V_m = 0.0;
    double grid_intercept_fraction = 0.0;
    bool converged = false;
    std::string failure;
};

class SpaceCharge2D final : public PhysicsModule {
public:
    std::string name() const override { return "space_charge_2d"; }
    std::vector<std::string> requires_keys() const override {
        return {"I_sat", "V_eff"};
    }
    std::vector<std::string> provides_keys() const override {
        return {"I_k_unassigned", "poisson_2d_iterations",
                "poisson_2d_cathode_field_V_m", "poisson_2d_converged",
                "poisson_2d_grid_intercept_fraction",
                "poisson_2d_hot_capacitance_converged"};
    }

    void configure(const DeviceConfig& cfg) override {
        area_ = cfg.geometry.cathode_area_m2;
        d_cg_ = cfg.geometry.d_cathode_grid_m;
        d_ga_ = cfg.geometry.d_grid_anode_m;
        pitch_m_ = cfg.geometry.grid.pitch_m;
        radius_m_ = cfg.geometry.grid.wire_radius_m;
        nx_ = positive_size(cfg, "poisson_nx", 41);
        ny_ = positive_size(cfg, "poisson_ny", 21);
        poisson_iterations_ = positive_size(cfg, "poisson_charge_iterations", 10000);
        charge_iterations_ = positive_size(cfg, "poisson_charge_outer_iterations", 100);
        root_iterations_ = positive_size(cfg, "poisson_current_iterations", 96);
        relaxation_ = cfg.params.count("poisson_charge_relaxation")
            ? cfg.params.at("poisson_charge_relaxation") : 0.8;
        field_tolerance_ = cfg.params.count("poisson_field_tolerance_V_m")
            ? cfg.params.at("poisson_field_tolerance_V_m") : 1e-2;
        grid_omega_ = cfg.params.count("poisson_sor_omega")
            ? cfg.params.at("poisson_sor_omega") : 1.65;
        cathode_index_ = find(cfg, Role::Cathode);
        grid_index_ = find(cfg, Role::Grid);
        anode_index_ = find(cfg, Role::Anode);
        if (area_ <= 0.0 || d_cg_ <= 0.0 || d_ga_ <= 0.0)
            throw std::domain_error("space_charge_2d: positive area and distances are required");
        if (pitch_m_ <= 0.0 || radius_m_ < 0.0 || !(pitch_m_ > 2.0 * radius_m_))
            throw std::domain_error(
                "space_charge_2d: grid pitch and wire radius are invalid");
        if (radius_m_ > 0.0 && (d_cg_ <= radius_m_ || d_ga_ <= radius_m_))
            throw std::domain_error(
                "space_charge_2d: grid wire radius must fit inside both electrode gaps");
        if (relaxation_ <= 0.0 || relaxation_ > 1.0)
            throw std::domain_error("space_charge_2d: poisson_charge_relaxation must be in (0, 1]");
        if (grid_omega_ != 0.0 && (grid_omega_ <= 1.0 || grid_omega_ >= 2.0))
            throw std::domain_error("space_charge_2d: poisson_sor_omega must be in (1, 2)");
        temperature_cfg_ = cfg.cathode_temperature_K;
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        if (cathode_index_ < 0 || grid_index_ < 0 || anode_index_ < 0)
            throw std::domain_error("space_charge_2d: cathode, grid and anode are required");

        const double voltage = std::max(0.0, res.diagnostics.at("V_eff"));
        const double saturation_current = std::max(0.0, res.diagnostics.at("I_sat"));
        const double j_sat = area_ > 0.0 ? saturation_current / area_ : 0.0;
        const double temperature = op.cathode_temperature_K > 0.0
            ? op.cathode_temperature_K : temperature_cfg_;

        const double vg = op.v[static_cast<size_t>(grid_index_)];
        const double va = op.v[static_cast<size_t>(anode_index_)];
        const StructuredMesh2D mesh = make_mesh();
        const std::vector<char> fixed = make_fixed_mask(mesh);
        const std::vector<double> initial = make_initial_field(mesh, vg, va);

        PoissonTrial zero_current = solve_trial(mesh, fixed, initial, vg, va, 0.0, temperature);
        if (!zero_current.converged)
            throw std::runtime_error("space_charge_2d: zero-current Laplace solve did not converge");

        double current_density = 0.0;
        double residual = zero_current.cathode_field_V_m;
        double grid_intercept_fraction = 0.0;
        size_t used_iterations = 0;
        std::vector<double> operating_phi = zero_current.phi;
        bool root_converged = voltage <= 0.0 || j_sat <= 0.0;
        if (voltage > 0.0 && j_sat > 0.0 && residual > 0.0) {
            double lower = 0.0;
            double upper = j_sat;
            PoissonTrial lower_trial = zero_current;
            PoissonTrial upper_trial;
            const double child_langmuir_density =
                (4.0 / 9.0) * constants::eps0 *
                std::sqrt(2.0 * constants::q / constants::me) *
                std::pow(voltage, 1.5) /
                std::pow(d_cg_ + d_ga_, 2);
            double probe_current =
                std::min(j_sat, child_langmuir_density);
            bool bracketed = false;
            for (size_t iteration = 0; iteration < root_iterations_; ++iteration) {
                PoissonTrial probe = solve_trial(
                    mesh, fixed, lower_trial.phi, vg, va,
                    probe_current, temperature);
                if (!probe.converged) {
                    double failed_upper = probe_current;
                    for (size_t refinement = 0;
                         refinement < root_iterations_; ++refinement) {
                        const double midpoint =
                            0.5 * (lower + failed_upper);
                        if (midpoint <= lower || midpoint >= failed_upper)
                            break;
                        probe = solve_trial(
                            mesh, fixed, lower_trial.phi, vg, va,
                            midpoint, temperature);
                        if (!probe.converged) {
                            failed_upper = midpoint;
                            continue;
                        }
                        if (probe.cathode_field_V_m < 0.0) {
                            upper = midpoint;
                            upper_trial = std::move(probe);
                            bracketed = true;
                            break;
                        }
                        lower = midpoint;
                        lower_trial = std::move(probe);
                    }
                    if (!bracketed)
                        throw std::runtime_error(
                            "space_charge_2d: could not bracket cathode-field "
                            "root before the charge iteration failed");
                    break;
                }
                if (probe.cathode_field_V_m < 0.0) {
                    upper = probe_current;
                    upper_trial = std::move(probe);
                    bracketed = true;
                    break;
                }
                lower = probe_current;
                lower_trial = std::move(probe);
                operating_phi = lower_trial.phi;
                if (probe_current >= j_sat) {
                    current_density = j_sat;
                    residual = lower_trial.cathode_field_V_m;
                    grid_intercept_fraction =
                        lower_trial.grid_intercept_fraction;
                    root_converged = true;
                    break;
                }
                probe_current = std::min(j_sat, 2.0 * probe_current);
            }
            if (!root_converged && bracketed) {
                double lower_field = lower_trial.cathode_field_V_m;
                double upper_field = upper_trial.cathode_field_V_m;
                int previous_update = 0;
                for (size_t iteration = 0; iteration < root_iterations_; ++iteration) {
                    const double current_span = upper - lower;
                    if (!std::isfinite(current_span) || current_span <= 0.0)
                        break;
                    const double field_span =
                        lower_field - upper_field;
                    double middle = lower +
                        (lower_field / field_span) * current_span;
                    if (!std::isfinite(middle) || middle <= lower ||
                        middle >= upper) {
                        middle = lower + 0.5 * current_span;
                    }
                    if (middle <= lower || middle >= upper)
                        break;
                    const double interpolation = (middle - lower) / current_span;
                    if (!std::isfinite(interpolation) ||
                        interpolation <= 0.0 || interpolation >= 1.0)
                        break;
                    std::vector<double> trial_initial(lower_trial.phi.size());
                    for (size_t i = 0; i < trial_initial.size(); ++i) {
                        trial_initial[i] =
                            (1.0 - interpolation) * lower_trial.phi[i] +
                            interpolation * upper_trial.phi[i];
                    }
                    PoissonTrial trial = solve_trial(
                        mesh, fixed, trial_initial, vg, va, middle, temperature);
                    if (!trial.converged)
                        throw std::runtime_error(
                            "space_charge_2d: Poisson solve failed inside current search: " +
                            trial.failure + " at J=" +
                            std::to_string(middle) + " A/m2");
                    residual = trial.cathode_field_V_m;
                    current_density = middle;
                    operating_phi = trial.phi;
                    grid_intercept_fraction =
                        trial.grid_intercept_fraction;
                    used_iterations = iteration + 1;
                    if (residual > 0.0) {
                        lower = middle;
                        lower_trial = std::move(trial);
                        lower_field = residual;
                        
                        if (previous_update == 1) upper_field *= 0.5;
                        previous_update = 1;
                    } else {
                        upper = middle;
                        upper_trial = std::move(trial);
                        upper_field = residual;
                        if (previous_update == -1) lower_field *= 0.5;
                        previous_update = -1;
                    }
                    if (std::abs(residual) < field_tolerance_) {
                        root_converged = true;
                        break;
                    }
                }
            }
        }

        const double current = current_density * area_;
        bool hot_capacitance_converged = false;
        if (root_converged && current_density >= 0.0) {
            const double voltage_step = std::max(
                1e-3, 1e-4 * std::max({1.0, std::abs(vg), std::abs(va)}));
            const PoissonTrial grid_plus = solve_trial(
                mesh, fixed, operating_phi, vg + voltage_step, va,
                current_density, temperature);
            const PoissonTrial grid_minus = solve_trial(
                mesh, fixed, operating_phi, vg - voltage_step, va,
                current_density, temperature);
            const PoissonTrial anode_plus = solve_trial(
                mesh, fixed, operating_phi, vg, va + voltage_step,
                current_density, temperature);
            const PoissonTrial anode_minus = solve_trial(
                mesh, fixed, operating_phi, vg, va - voltage_step,
                current_density, temperature);
            if (grid_plus.converged && grid_minus.converged &&
                anode_plus.converged && anode_minus.converged) {
                res.c = calculate_hot_capacitance(
                    mesh, grid_plus.phi, grid_minus.phi,
                    anode_plus.phi, anode_minus.phi,
                    voltage_step, res.i.size());
                hot_capacitance_converged = true;
            }
        }
        res.diagnostics["I_k_unassigned"] = current;
        res.diagnostics["poisson_2d_iterations"] = static_cast<double>(used_iterations);
        res.diagnostics["poisson_2d_cathode_field_V_m"] = residual;
        res.diagnostics["poisson_2d_converged"] = root_converged ? 1.0 : 0.0;
        res.diagnostics["poisson_2d_grid_intercept_fraction"] =
            grid_intercept_fraction;
        res.diagnostics["poisson_2d_hot_capacitance_converged"] =
            hot_capacitance_converged ? 1.0 : 0.0;
    }

private:
    static double dual_width(
        const std::vector<double>& axis,
        size_t index
    ) {
        if (index == 0) return 0.5 * (axis[1] - axis[0]);
        if (index + 1 == axis.size())
            return 0.5 * (axis[index] - axis[index - 1]);
        return 0.5 * (axis[index + 1] - axis[index - 1]);
    }

    static int find(const DeviceConfig& cfg, Role role) {
        for (size_t i = 0; i < cfg.electrodes.size(); ++i)
            if (cfg.electrodes[i].role == role) return static_cast<int>(i);
        return -1;
    }

    static size_t positive_size(const DeviceConfig& cfg, const char* key, size_t fallback) {
        const auto it = cfg.params.find(key);
        if (it == cfg.params.end()) return fallback;
        if (!std::isfinite(it->second) || std::floor(it->second) != it->second ||
            it->second < 3.0 || it->second > 10000.0)
            throw std::domain_error(std::string("space_charge_2d: invalid ") + key);
        return static_cast<size_t>(it->second);
    }

    StructuredMesh2D make_mesh() const {
        const double width = d_cg_ + d_ga_;
        const double height = pitch_m_ > 0.0 ? 0.5 * pitch_m_ : d_cg_;
        std::vector<double> refinements_x{d_cg_};
        std::vector<double> refinements_y;
        if (radius_m_ > 0.0 && d_cg_ > radius_m_ && d_ga_ > radius_m_)
            refinements_x = {d_cg_ - radius_m_, d_cg_, d_cg_ + radius_m_};
        if (radius_m_ > 0.0 && radius_m_ < height)
            refinements_y.push_back(radius_m_);
        return make_refined_mesh_2d(
            nx_, ny_, width, height,
            std::move(refinements_x), std::move(refinements_y));
    }

    static size_t nearest_index(const std::vector<double>& coordinates, double value) {
        return static_cast<size_t>(std::distance(
            coordinates.begin(),
            std::min_element(coordinates.begin(), coordinates.end(),
                [value](double left, double right) {
                    return std::abs(left - value) < std::abs(right - value);
                })
        ));
    }

    std::pair<size_t, size_t> wire_i_bounds(const StructuredMesh2D& mesh) const {
        if (radius_m_ > 0.0)
            return {nearest_index(mesh.x_m, d_cg_ - radius_m_),
                    nearest_index(mesh.x_m, d_cg_ + radius_m_)};
        const size_t center = nearest_index(mesh.x_m, d_cg_);
        return {center, center};
    }

    size_t wire_j(const StructuredMesh2D& mesh) const {
        if (radius_m_ <= 0.0) return 0;
        return nearest_index(mesh.y_m, std::min(radius_m_, mesh.y_m.back()));
    }

    std::vector<char> make_fixed_mask(const StructuredMesh2D& mesh) const {
        std::vector<char> fixed(mesh.nx * mesh.ny, 0);
        const auto [wire_left, wire_right] = wire_i_bounds(mesh);
        const size_t wj = wire_j(mesh);
        for (size_t j = 0; j < mesh.ny; ++j) {
            fixed[mesh.index(0, j)] = 1;
            fixed[mesh.index(mesh.nx - 1, j)] = 1;
        }
        for (size_t j = 0; j <= wj && j < mesh.ny; ++j) {
            for (size_t i = wire_left; i <= wire_right; ++i)
                fixed[mesh.index(i, j)] = 1;
        }
        return fixed;
    }

    std::vector<double> make_initial_field(
        const StructuredMesh2D& mesh,
        double vg,
        double va
    ) const {
        std::vector<double> phi(mesh.nx * mesh.ny, 0.0);
        const auto [wire_left, wire_right] = wire_i_bounds(mesh);
        const size_t wj = wire_j(mesh);
        for (size_t j = 0; j < mesh.ny; ++j) {
            for (size_t i = 0; i < mesh.nx; ++i) {
                const double x_fraction =
                    mesh.x_m[i] / (d_cg_ + d_ga_);
                phi[mesh.index(i, j)] = x_fraction * va;
            }
        }
        for (size_t j = 0; j <= wj && j < mesh.ny; ++j) {
            for (size_t i = wire_left; i <= wire_right; ++i)
                phi[mesh.index(i, j)] = vg;
        }
        return phi;
    }

    static std::pair<size_t, double> coordinate_cell(
        const std::vector<double>& axis,
        double coordinate
    ) {
        if (!std::isfinite(coordinate))
            throw std::domain_error(
                "space_charge_2d: non-finite trajectory coordinate");
        if (coordinate <= axis.front()) return {0, 0.0};
        if (coordinate >= axis.back())
            return {axis.size() - 2, 1.0};
        const auto upper = std::upper_bound(
            axis.begin(), axis.end(), coordinate);
        const size_t lower = static_cast<size_t>(
            std::distance(axis.begin(), upper) - 1);
        const double fraction =
            (coordinate - axis[lower]) /
            (axis[lower + 1] - axis[lower]);
        return {lower, fraction};
    }

    static double interpolate(
        const StructuredMesh2D& mesh,
        const std::vector<double>& values,
        double x,
        double y
    ) {
        const auto [i, fx] = coordinate_cell(mesh.x_m, x);
        const auto [j, fy] = coordinate_cell(mesh.y_m, y);
        const double lower_left = values[mesh.index(i, j)];
        const double lower_right = values[mesh.index(i + 1, j)];
        const double upper_left = values[mesh.index(i, j + 1)];
        const double upper_right = values[mesh.index(i + 1, j + 1)];
        if (!std::isfinite(lower_left) || !std::isfinite(lower_right) ||
            !std::isfinite(upper_left) || !std::isfinite(upper_right))
            throw std::runtime_error(
                "space_charge_2d: non-finite interpolation node");
        const double lower =
            (1.0 - fx) * lower_left + fx * lower_right;
        const double upper =
            (1.0 - fx) * upper_left + fx * upper_right;
        return (1.0 - fy) * lower + fy * upper;
    }

    static std::vector<double> y_gradient(
        const StructuredMesh2D& mesh,
        const std::vector<double>& phi
    ) {
        std::vector<double> gradient(phi.size(), 0.0);
        for (size_t j = 1; j + 1 < mesh.ny; ++j) {
            const double h_minus = mesh.y_m[j] - mesh.y_m[j - 1];
            const double h_plus = mesh.y_m[j + 1] - mesh.y_m[j];
            for (size_t i = 0; i < mesh.nx; ++i) {
                const double previous = phi[mesh.index(i, j - 1)];
                const double current = phi[mesh.index(i, j)];
                const double next = phi[mesh.index(i, j + 1)];
                gradient[mesh.index(i, j)] =
                    -h_plus * previous /
                        (h_minus * (h_minus + h_plus)) +
                    (h_plus - h_minus) * current /
                        (h_minus * h_plus) +
                    h_minus * next /
                        (h_plus * (h_minus + h_plus));
            }
        }
        return gradient;
    }

    static void reflect_at_symmetry(
        double& y,
        double& velocity_y,
        double height
    ) {
        const double period = 2.0 * height;
        double phase = std::fmod(y, period);
        if (phase < 0.0) phase += period;
        if (phase > height) {
            y = period - phase;
            velocity_y = -velocity_y;
        } else {
            y = phase;
        }
    }

    double trace_trajectories(
        const StructuredMesh2D& mesh,
        const std::vector<double>& phi,
        double current_density,
        double temperature,
        std::vector<double>& source
    ) const {
        std::fill(source.begin(), source.end(), 0.0);
        if (current_density <= 0.0) return 0.0;

        constexpr double sqrt_two = 1.4142135623730950488;
        constexpr double sqrt_three = 1.7320508075688772935;
        const std::array<double, 2> normal_energy{
            2.0 - sqrt_two, 2.0 + sqrt_two};
        const std::array<double, 2> normal_weight{
            (2.0 + sqrt_two) / 4.0, (2.0 - sqrt_two) / 4.0};
        const std::array<double, 3> transverse_velocity{
            0.0, -sqrt_three, sqrt_three};
        const std::array<double, 3> transverse_weight{
            2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0};
        const double thermal_energy =
            constants::kB * std::max(temperature, 1.0) / constants::me;
        const double height = mesh.y_m.back() - mesh.y_m.front();
        const std::vector<double> gradient = y_gradient(mesh, phi);
        if (std::any_of(phi.begin(), phi.end(), [](double value) {
                return !std::isfinite(value);
            }))
            throw std::runtime_error(
                "space_charge_2d: non-finite potential before tracing");
        if (std::any_of(gradient.begin(), gradient.end(), [](double value) {
                return !std::isfinite(value);
            }))
            throw std::runtime_error(
                "space_charge_2d: non-finite field before tracing");
        double total_weight = 0.0;
        double intercepted_weight = 0.0;

        const auto deposit_charge = [&](double x, double y, double dt,
                                        double current_per_depth) {
            if (dt <= 0.0) return;
            const auto [x_cell, x_fraction] =
                coordinate_cell(mesh.x_m, x);
            const auto [y_cell, y_fraction] =
                coordinate_cell(mesh.y_m, y);
            const std::array<size_t, 2> x_indices{x_cell, x_cell + 1};
            const std::array<size_t, 2> y_indices{y_cell, y_cell + 1};
            const std::array<double, 2> x_weights{
                1.0 - x_fraction, x_fraction};
            const std::array<double, 2> y_weights{
                1.0 - y_fraction, y_fraction};
            for (size_t ix = 0; ix < x_indices.size(); ++ix) {
                for (size_t iy = 0; iy < y_indices.size(); ++iy) {
                    const size_t i = x_indices[ix];
                    const size_t j = y_indices[iy];
                    const double cell_area =
                        dual_width(mesh.x_m, i) *
                        dual_width(mesh.y_m, j);
                    source[mesh.index(i, j)] +=
                        current_per_depth * dt *
                        x_weights[ix] * y_weights[iy] /
                        (constants::eps0 * cell_area);
                }
            }
        };

        for (size_t launch = 0; launch < mesh.ny; ++launch) {
            const double width_y = dual_width(mesh.y_m, launch);
            for (size_t normal = 0; normal < normal_energy.size(); ++normal) {
                const double velocity_x =
                    std::sqrt(2.0 * thermal_energy * normal_energy[normal]);
                for (size_t transverse = 0;
                     transverse < transverse_velocity.size(); ++transverse) {
                    const double weight =
                        width_y * normal_weight[normal] *
                        transverse_weight[transverse];
                    total_weight += weight;
                    double y = mesh.y_m[launch];
                    double velocity_y =
                        transverse_velocity[transverse] *
                        std::sqrt(thermal_energy);
                    const double initial_speed_squared =
                        velocity_x * velocity_x + velocity_y * velocity_y;
                    bool hit_grid = false;

                    for (size_t i = 0; i + 1 < mesh.nx; ++i) {
                        const double x0 = mesh.x_m[i];
                        const double x1 = mesh.x_m[i + 1];
                        const double dx = x1 - x0;
                        const double phi_start =
                            interpolate(mesh, phi, x0, y);
                        if (!std::isfinite(phi_start))
                            throw std::runtime_error(
                                "space_charge_2d: non-finite interpolated potential");
                        if (!std::isfinite(velocity_y))
                            throw std::runtime_error(
                                "space_charge_2d: non-finite transverse velocity");
                        const double speed_squared =
                            initial_speed_squared +
                            2.0 * constants::q * phi_start /
                                constants::me;
                        if (!std::isfinite(speed_squared))
                            throw std::runtime_error(
                                "space_charge_2d: non-finite trajectory speed");
                        const double velocity_x_squared =
                            speed_squared - velocity_y * velocity_y;
                        if (!std::isfinite(velocity_x_squared))
                            throw std::runtime_error(
                                "space_charge_2d: non-finite trajectory energy");
                        if (velocity_x_squared <= 0.0) break;
                        const double vx = std::sqrt(velocity_x_squared);
                        const double dt = dx / vx;
                        const double x_middle = 0.5 * (x0 + x1);
                        double y_middle = y + 0.5 * velocity_y * dt;
                        if (!std::isfinite(dt) || !std::isfinite(y_middle))
                            throw std::runtime_error(
                                "space_charge_2d: non-finite trajectory step");
                        double velocity_y_middle = velocity_y;
                        reflect_at_symmetry(
                            y_middle, velocity_y_middle, height);
                        const double acceleration_y =
                            constants::q / constants::me *
                            interpolate(
                                mesh, gradient, x_middle, y_middle);
                        if (!std::isfinite(acceleration_y))
                            throw std::runtime_error(
                                "space_charge_2d: non-finite trajectory acceleration");
                        double velocity_y_next =
                            velocity_y + acceleration_y * dt;
                        double y_next =
                            y + 0.5 * (velocity_y + velocity_y_next) * dt;
                        if (!std::isfinite(velocity_y_next) ||
                            !std::isfinite(y_next))
                            throw std::runtime_error(
                                "space_charge_2d: non-finite trajectory update");
                        reflect_at_symmetry(
                            y_next, velocity_y_next, height);

                        const bool enters_wire =
                            radius_m_ > 0.0 &&
                            x_middle >= d_cg_ - radius_m_ &&
                            x_middle <= d_cg_ + radius_m_ &&
                            y_middle <= radius_m_;
                        double segment_fraction = 1.0;
                        if (enters_wire) {
                            hit_grid = true;
                            intercepted_weight += weight;
                            segment_fraction = std::clamp(
                                (d_cg_ - radius_m_ - x0) / dx, 0.0, 1.0);
                        }

                        const double y_deposit =
                            y + 0.5 * (y_middle - y) * segment_fraction;
                        const double x_deposit =
                            x0 + 0.5 * dx * segment_fraction;
                        const double current_per_depth =
                            current_density * width_y *
                            normal_weight[normal] *
                            transverse_weight[transverse];
                        deposit_charge(
                            x_deposit, y_deposit,
                            dt * segment_fraction, current_per_depth);
                        if (hit_grid) break;
                        y = y_next;
                        velocity_y = velocity_y_next;
                    }
                }
            }
        }
        if (total_weight <= 0.0)
            throw std::runtime_error(
                "space_charge_2d: trajectory quadrature has zero weight");
        return intercepted_weight / total_weight;
    }

    PoissonTrial solve_trial(
        const StructuredMesh2D& mesh,
        const std::vector<char>& fixed,
        const std::vector<double>& initial,
        double vg,
        double va,
        double current_density,
        double temperature
    ) const {
        PoissonTrial trial;
        trial.phi = initial;
        if (std::any_of(trial.phi.begin(), trial.phi.end(), [](double value) {
                return !std::isfinite(value);
            }))
            throw std::runtime_error(
                "space_charge_2d: non-finite initial potential for Poisson trial");
        std::vector<double> source(mesh.nx * mesh.ny, 0.0);
        const auto [wire_left, wire_right] = wire_i_bounds(mesh);
        const size_t wj = wire_j(mesh);
        const double omega = grid_omega_;
        const double potential_tolerance =
            1e-6 * std::max({1.0, std::abs(vg), std::abs(va)});
        double last_max_change = 0.0;

        for (size_t iteration = 0; iteration < charge_iterations_; ++iteration) {
            trial.grid_intercept_fraction = trace_trajectories(
                mesh, trial.phi, current_density, temperature, source);

            std::vector<double> updated = trial.phi;
            bool linear_solve_converged = false;
            if (omega == 0.0) {
                const ConjugateGradientLinearSolver solver(
                    poisson_iterations_, 1e-9);
                linear_solve_converged =
                    solver.solve_poisson(mesh, updated, source, fixed);
            } else {
                linear_solve_converged = sor_solve_poisson(
                    mesh, updated, source, fixed, omega,
                    poisson_iterations_, potential_tolerance);
            }
            if (!linear_solve_converged) {
                trial.failure = omega == 0.0
                    ? "conjugate-gradient iteration did not converge"
                    : "SOR iteration did not converge";
                return trial;
            }

            double max_change = 0.0;
            for (size_t i = 0; i < updated.size(); ++i) {
                const double relaxed = (1.0 - relaxation_) * trial.phi[i] +
                                       relaxation_ * updated[i];
                if (!std::isfinite(relaxed))
                    throw std::runtime_error(
                        "space_charge_2d: non-finite relaxed potential");
                max_change = std::max(max_change, std::abs(relaxed - trial.phi[i]));
                trial.phi[i] = relaxed;
            }
            last_max_change = max_change;
            for (size_t j = 0; j < mesh.ny; ++j) {
                trial.phi[mesh.index(0, j)] = 0.0;
                trial.phi[mesh.index(mesh.nx - 1, j)] = va;
            }
            for (size_t j = 0; j <= wj && j < mesh.ny; ++j) {
                for (size_t i = wire_left; i <= wire_right; ++i)
                    trial.phi[mesh.index(i, j)] = vg;
            }
            if (max_change < potential_tolerance) {
                trial.converged = true;
                break;
            }
        }

        if (current_density == 0.0) {
            trial.converged = true;
        }

        if (!trial.converged) {
            trial.failure = "charge iteration did not converge (last potential change " +
                std::to_string(last_max_change) + " V, tolerance " +
                std::to_string(potential_tolerance) + " V)";
            return trial;
        }
        double field_sum = 0.0;
        const double cathode_spacing = mesh.x_m[1] - mesh.x_m[0];
        for (size_t j = 0; j < mesh.ny; ++j) {
            const double field =
                (trial.phi[mesh.index(1, j)] -
                 trial.phi[mesh.index(0, j)]) / cathode_spacing;
            field_sum += dual_width(mesh.y_m, j) * field;
        }
        trial.cathode_field_V_m =
            field_sum / (mesh.y_m.back() - mesh.y_m.front());
        return trial;
    }

    std::vector<std::vector<double>> calculate_hot_capacitance(
        const StructuredMesh2D& mesh,
        const std::vector<double>& grid_plus,
        const std::vector<double>& grid_minus,
        const std::vector<double>& anode_plus,
        const std::vector<double>& anode_minus,
        double voltage_step,
        size_t electrode_count
    ) const {
        std::vector<std::vector<double>> local_basis(
            3, std::vector<double>(mesh.nx * mesh.ny, 0.0));
        for (size_t k = 0; k < mesh.nx * mesh.ny; ++k) {
            const double grid_derivative =
                (grid_plus[k] - grid_minus[k]) / (2.0 * voltage_step);
            const double anode_derivative =
                (anode_plus[k] - anode_minus[k]) / (2.0 * voltage_step);
            local_basis[0][k] = -(grid_derivative + anode_derivative);
            local_basis[1][k] = grid_derivative;
            local_basis[2][k] = anode_derivative;
        }

        std::vector<std::vector<double>> matrix(
            3, std::vector<double>(3, 0.0));
        const double scale =
            2.0 * constants::eps0 * area_ / pitch_m_;
        for (size_t j = 0; j < mesh.ny; ++j) {
            const double width_y = dual_width(mesh.y_m, j);
            for (size_t i = 0; i + 1 < mesh.nx; ++i) {
                const double coefficient =
                    width_y / (mesh.x_m[i + 1] - mesh.x_m[i]);
                for (size_t a = 0; a < 3; ++a) {
                    const double delta_a =
                        local_basis[a][mesh.index(i + 1, j)] -
                        local_basis[a][mesh.index(i, j)];
                    for (size_t b = 0; b < 3; ++b) {
                        const double delta_b =
                            local_basis[b][mesh.index(i + 1, j)] -
                            local_basis[b][mesh.index(i, j)];
                        matrix[a][b] += coefficient * delta_a * delta_b;
                    }
                }
            }
        }
        for (size_t j = 0; j + 1 < mesh.ny; ++j) {
            const double dy = mesh.y_m[j + 1] - mesh.y_m[j];
            for (size_t i = 0; i < mesh.nx; ++i) {
                const double coefficient =
                    dual_width(mesh.x_m, i) / dy;
                for (size_t a = 0; a < 3; ++a) {
                    const double delta_a =
                        local_basis[a][mesh.index(i, j + 1)] -
                        local_basis[a][mesh.index(i, j)];
                    for (size_t b = 0; b < 3; ++b) {
                        const double delta_b =
                            local_basis[b][mesh.index(i, j + 1)] -
                            local_basis[b][mesh.index(i, j)];
                        matrix[a][b] += coefficient * delta_a * delta_b;
                    }
                }
            }
        }
        for (auto& row : matrix)
            for (double& value : row)
                value *= scale;

        std::vector<std::vector<double>> ordered(
            electrode_count, std::vector<double>(electrode_count, 0.0));
        const std::array<int, 3> device_indices{
            cathode_index_, grid_index_, anode_index_};
        for (size_t a = 0; a < 3; ++a)
            for (size_t b = 0; b < 3; ++b)
                ordered[static_cast<size_t>(device_indices[a])]
                       [static_cast<size_t>(device_indices[b])] = matrix[a][b];
        return ordered;
    }

    int cathode_index_ = -1;
    int grid_index_ = -1;
    int anode_index_ = -1;
    size_t nx_ = 41;
    size_t ny_ = 21;
    size_t poisson_iterations_ = 10000;
    size_t charge_iterations_ = 30;
    size_t root_iterations_ = 96;
    double area_ = 0.0;
    double d_cg_ = 0.0;
    double d_ga_ = 0.0;
    double pitch_m_ = 0.0;
    double radius_m_ = 0.0;
    double relaxation_ = 0.8;
    double field_tolerance_ = 1e-2;
    double grid_omega_ = 1.65;
    double temperature_cfg_ = 1050.0;
};

}  

void register_space_charge_2d(Registry& r) {
    r.add("space_charge_2d", [] { return std::make_unique<SpaceCharge2D>(); });
}

}  
