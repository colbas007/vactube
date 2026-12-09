
#include "vactube/modules.hpp"
#include "vactube/numerics.hpp"
#include "vactube/device.hpp"
#include "vactube/constants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vactube {
namespace {

class Poisson2D final : public PhysicsModule {
public:
    std::string name() const override { return "poisson_2d"; }

    std::vector<std::string> provides_keys() const override {
        return {"mu", "V_eff", "V_g_eff", "E_k_laplace"};
    }

    void configure(const DeviceConfig& cfg) override {
        ik_ = find_index(cfg, Role::Cathode);
        ig_ = find_index(cfg, Role::Grid);
        ia_ = find_index(cfg, Role::Anode);
        area_m2_ = cfg.geometry.cathode_area_m2;
        d_cg_ = cfg.geometry.d_cathode_grid_m;
        d_ga_ = cfg.geometry.d_grid_anode_m;
        pitch_m_ = cfg.geometry.grid.pitch_m;
        radius_m_ = cfg.geometry.grid.wire_radius_m;
        if (cfg.geometry.type != GeometryType::Planar ||
            !cfg.geometry.planes.empty()) {
            throw std::domain_error(
                "poisson_2d: only legacy planar triode geometry is supported");
        }
        if (cfg.electrodes.size() != 3 || ik_ < 0 || ig_ < 0 || ia_ < 0)
            throw std::domain_error("poisson_2d: exactly one cathode, grid and anode are required");
        if (area_m2_ <= 0.0)
            throw std::domain_error("poisson_2d: cathode area must be positive");
        nx_ = positive_size(cfg, "poisson_nx", 61);
        ny_ = positive_size(cfg, "poisson_ny", 31);
        nx_ = std::max<size_t>(nx_, 21);
        ny_ = std::max<size_t>(ny_, 11);
        contact_potential_ = cfg.params.count("contact_potential_V")
            ? cfg.params.at("contact_potential_V") : 0.0;
        if (d_cg_ <= 0.0 || d_ga_ <= 0.0)
            throw std::domain_error("poisson_2d: electrode distances must be positive");
        if (pitch_m_ <= 0.0 || radius_m_ < 0.0 || !(pitch_m_ > 2.0 * radius_m_))
            throw std::domain_error("poisson_2d: grid pitch and wire radius are invalid");
        if (radius_m_ > 0.0 && (d_cg_ <= radius_m_ || d_ga_ <= radius_m_))
            throw std::domain_error(
                "poisson_2d: grid wire radius must fit inside both electrode gaps");
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        if (ik_ < 0 || ig_ < 0 || ia_ < 0)
            throw std::domain_error("poisson_2d: device needs a grid and an anode");

        const StructuredMesh2D mesh = make_mesh();
        const std::vector<int> electrodes = make_electrode_mask(mesh);
        const std::vector<double> cathode = solve_basis(mesh, electrodes, 0);
        const std::vector<double> grid = solve_basis(mesh, electrodes, 1);
        const std::vector<double> anode = solve_basis(mesh, electrodes, 2);
        const double mu = calculate_mu(mesh, grid, anode);
        const double vg = op.v[static_cast<size_t>(ig_)];
        const double va = op.v[static_cast<size_t>(ia_)];
        const double vg_eff = vg + contact_potential_;
        const double v_eff = vg_eff + va / mu;
        const double field = calculate_cathode_field(mesh, grid, anode, vg_eff, va);

        res.c = calculate_capacitance_matrix(mesh, cathode, grid, anode);
        res.diagnostics["mu"] = mu;
        res.diagnostics["V_eff"] = v_eff;
        res.diagnostics["V_g_eff"] = vg_eff;
        res.diagnostics["E_k_laplace"] = field;
    }

private:
    static size_t positive_size(
        const DeviceConfig& cfg,
        const char* key,
        size_t fallback
    ) {
        const auto it = cfg.params.find(key);
        if (it == cfg.params.end()) return fallback;
        if (!std::isfinite(it->second) || std::floor(it->second) != it->second ||
            it->second < 3.0 ||
            it->second > 10000.0) {
            throw std::domain_error(
                std::string("poisson_2d: invalid ") + key);
        }
        return static_cast<size_t>(it->second);
    }

    static int find_index(const DeviceConfig& cfg, Role role) {
        for (size_t i = 0; i < cfg.electrodes.size(); ++i)
            if (cfg.electrodes[i].role == role) return static_cast<int>(i);
        return -1;
    }

    static double dual_width(const std::vector<double>& axis, size_t index) {
        if (index == 0) return 0.5 * (axis[1] - axis[0]);
        if (index + 1 == axis.size())
            return 0.5 * (axis[index] - axis[index - 1]);
        return 0.5 * (axis[index + 1] - axis[index - 1]);
    }

    std::vector<int> make_electrode_mask(const StructuredMesh2D& mesh) const {
        std::vector<int> labels(mesh.nx * mesh.ny, -1);
        for (size_t j = 0; j < mesh.ny; ++j) {
            labels[mesh.index(0, j)] = 0;
            labels[mesh.index(mesh.nx - 1, j)] = 2;
        }
        const auto [wire_left, wire_right] = wire_i_bounds(mesh);
        const size_t wire_top = wire_j(mesh);
        for (size_t j = 0; j <= wire_top && j < mesh.ny; ++j) {
            for (size_t i = wire_left; i <= wire_right; ++i) {
                labels[mesh.index(i, j)] = 1;
            }
        }
        return labels;
    }

    std::vector<double> solve_basis(
        const StructuredMesh2D& mesh,
        const std::vector<int>& electrodes,
        int energized_electrode
    ) const {
        std::vector<double> phi(mesh.nx * mesh.ny, 0.0);
        std::vector<double> rho(phi.size(), 0.0);
        std::vector<char> fixed(phi.size(), 0);
        for (size_t k = 0; k < electrodes.size(); ++k) {
            if (electrodes[k] >= 0) {
                fixed[k] = 1;
                phi[k] = electrodes[k] == energized_electrode ? 1.0 : 0.0;
            }
        }
        const ConjugateGradientLinearSolver solver(20000, 1e-9);
        if (!solver.solve_poisson(mesh, phi, rho, fixed))
            throw std::runtime_error("poisson_2d: electrode basis solve did not converge");
        return phi;
    }

    double mean_cathode_adjacent_potential(
        const StructuredMesh2D& mesh,
        const std::vector<double>& potential
    ) const {
        double sum = 0.0;
        for (size_t j = 0; j < mesh.ny; ++j)
            sum += dual_width(mesh.y_m, j) * potential[mesh.index(1, j)];
        return sum / (mesh.y_m.back() - mesh.y_m.front());
    }

    double calculate_mu(
        const StructuredMesh2D& mesh,
        const std::vector<double>& grid,
        const std::vector<double>& anode
    ) const {
        const double grid_response = mean_cathode_adjacent_potential(mesh, grid);
        const double anode_response = mean_cathode_adjacent_potential(mesh, anode);
        if (!std::isfinite(grid_response) || !std::isfinite(anode_response) ||
            std::abs(anode_response) <= std::numeric_limits<double>::epsilon()) {
            throw std::runtime_error(
                "poisson_2d: anode response is too small to determine mu");
        }
        const double mu = grid_response / anode_response;
        if (!std::isfinite(mu) || mu <= 0.0)
            throw std::runtime_error("poisson_2d: computed mu is not positive and finite");
        return mu;
    }

    double calculate_cathode_field(
        const StructuredMesh2D& mesh,
        const std::vector<double>& grid,
        const std::vector<double>& anode,
        double grid_voltage,
        double anode_voltage
    ) const {
        const double dx = mesh.x_m[1] - mesh.x_m[0];
        double field_sum = 0.0;
        for (size_t j = 0; j < mesh.ny; ++j) {
            const double potential =
                grid_voltage * grid[mesh.index(1, j)] +
                anode_voltage * anode[mesh.index(1, j)];
            field_sum += dual_width(mesh.y_m, j) * potential / dx;
        }
        return field_sum / (mesh.y_m.back() - mesh.y_m.front());
    }

    std::vector<std::vector<double>> calculate_capacitance_matrix(
        const StructuredMesh2D& mesh,
        const std::vector<double>& cathode,
        const std::vector<double>& grid,
        const std::vector<double>& anode
    ) const {
        const std::array<const std::vector<double>*, 3> basis{
            &cathode, &grid, &anode};
        std::vector<std::vector<double>> matrix(
            3, std::vector<double>(3, 0.0));
        const double active_length_m = area_m2_ / pitch_m_;
        const double scale = 2.0 * constants::eps0 * active_length_m;

        for (size_t j = 0; j < mesh.ny; ++j) {
            const double width_y = dual_width(mesh.y_m, j);
            for (size_t i = 0; i + 1 < mesh.nx; ++i) {
                const double coefficient =
                    width_y / (mesh.x_m[i + 1] - mesh.x_m[i]);
                const size_t left = mesh.index(i, j);
                const size_t right = mesh.index(i + 1, j);
                for (size_t a = 0; a < basis.size(); ++a) {
                    const double delta_a =
                        (*basis[a])[right] - (*basis[a])[left];
                    for (size_t b = 0; b < basis.size(); ++b) {
                        const double delta_b =
                            (*basis[b])[right] - (*basis[b])[left];
                        matrix[a][b] += coefficient * delta_a * delta_b;
                    }
                }
            }
        }
        for (size_t j = 0; j + 1 < mesh.ny; ++j) {
            const double dy = mesh.y_m[j + 1] - mesh.y_m[j];
            for (size_t i = 0; i < mesh.nx; ++i) {
                const double coefficient = dual_width(mesh.x_m, i) / dy;
                const size_t bottom = mesh.index(i, j);
                const size_t top = mesh.index(i, j + 1);
                for (size_t a = 0; a < basis.size(); ++a) {
                    const double delta_a =
                        (*basis[a])[top] - (*basis[a])[bottom];
                    for (size_t b = 0; b < basis.size(); ++b) {
                        const double delta_b =
                            (*basis[b])[top] - (*basis[b])[bottom];
                        matrix[a][b] += coefficient * delta_a * delta_b;
                    }
                }
            }
        }
        for (auto& row : matrix)
            for (double& value : row)
                value *= scale;

        std::vector<std::vector<double>> ordered(
            3, std::vector<double>(3, 0.0));
        const std::array<int, 3> device_indices{ik_, ig_, ia_};
        for (size_t a = 0; a < basis.size(); ++a)
            for (size_t b = 0; b < basis.size(); ++b)
                ordered[static_cast<size_t>(device_indices[a])]
                       [static_cast<size_t>(device_indices[b])] = matrix[a][b];
        return ordered;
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

    double area_m2_ = 0.0;
    int ik_ = -1;
    int ig_ = -1;
    int ia_ = -1;
    double d_cg_ = 1.0;
    double d_ga_ = 1.0;
    double pitch_m_ = 1.0;
    double radius_m_ = 1.0;
    double contact_potential_ = 0.0;
    size_t nx_ = 61;
    size_t ny_ = 31;
};

}  

void register_poisson_2d(Registry& r) {
    r.add("poisson_2d", [] { return std::make_unique<Poisson2D>(); });
}

}  
