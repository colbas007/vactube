
#include "vactube/numerics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace vactube {
namespace {

bool valid_axis(const std::vector<double>& coordinates, size_t count, double spacing) {
    if (coordinates.empty()) return std::isfinite(spacing) && spacing > 0.0;
    if (coordinates.size() != count) return false;
    for (size_t i = 0; i < count; ++i) {
        if (!std::isfinite(coordinates[i]) ||
            (i > 0 && coordinates[i] <= coordinates[i - 1])) {
            return false;
        }
    }
    return true;
}

double interval(
    const std::vector<double>& coordinates,
    double uniform_spacing,
    size_t index
) {
    return coordinates.empty()
        ? uniform_spacing
        : coordinates[index + 1] - coordinates[index];
}

double dual_width(
    const std::vector<double>& coordinates,
    double uniform_spacing,
    size_t count,
    size_t index
) {
    if (index == 0) return 0.5 * interval(coordinates, uniform_spacing, 0);
    if (index + 1 == count)
        return 0.5 * interval(coordinates, uniform_spacing, index - 1);
    return 0.5 * (
        interval(coordinates, uniform_spacing, index - 1) +
        interval(coordinates, uniform_spacing, index)
    );
}

struct Stencil {
    std::array<size_t, 4> neighbors{};
    std::array<double, 4> coefficients{};
    size_t count = 0;
    double diagonal = 0.0;
    double control_area_m2 = 0.0;
};

void add_neighbor(Stencil& stencil, size_t index, double coefficient) {
    stencil.neighbors[stencil.count] = index;
    stencil.coefficients[stencil.count] = coefficient;
    stencil.diagonal += coefficient;
    ++stencil.count;
}

Stencil make_stencil(const StructuredMesh2D& mesh, size_t i, size_t j) {
    Stencil stencil;
    if (i == 0) {
        const double h = interval(mesh.x_m, mesh.hx, 0);
        add_neighbor(stencil, mesh.index(i + 1, j), 2.0 / (h * h));
    } else if (i + 1 == mesh.nx) {
        const double h = interval(mesh.x_m, mesh.hx, i - 1);
        add_neighbor(stencil, mesh.index(i - 1, j), 2.0 / (h * h));
    } else {
        const double h_left = interval(mesh.x_m, mesh.hx, i - 1);
        const double h_right = interval(mesh.x_m, mesh.hx, i);
        const double scale = 2.0 / (h_left + h_right);
        add_neighbor(stencil, mesh.index(i - 1, j), scale / h_left);
        add_neighbor(stencil, mesh.index(i + 1, j), scale / h_right);
    }

    if (j == 0) {
        const double h = interval(mesh.y_m, mesh.hy, 0);
        add_neighbor(stencil, mesh.index(i, j + 1), 2.0 / (h * h));
    } else if (j + 1 == mesh.ny) {
        const double h = interval(mesh.y_m, mesh.hy, j - 1);
        add_neighbor(stencil, mesh.index(i, j - 1), 2.0 / (h * h));
    } else {
        const double h_bottom = interval(mesh.y_m, mesh.hy, j - 1);
        const double h_top = interval(mesh.y_m, mesh.hy, j);
        const double scale = 2.0 / (h_bottom + h_top);
        add_neighbor(stencil, mesh.index(i, j - 1), scale / h_bottom);
        add_neighbor(stencil, mesh.index(i, j + 1), scale / h_top);
    }

    stencil.control_area_m2 =
        dual_width(mesh.x_m, mesh.hx, mesh.nx, i) *
        dual_width(mesh.y_m, mesh.hy, mesh.ny, j);
    return stencil;
}

}  

SorLinearSolver::SorLinearSolver(
    double omega,
    size_t max_iterations,
    double tolerance
) : omega_(omega),
    max_iterations_(max_iterations),
    tolerance_(tolerance) {}

bool SorLinearSolver::solve_poisson(
    const StructuredMesh2D& mesh,
    std::vector<double>& phi,
    const std::vector<double>& rho,
    const std::vector<char>& dirichlet
) const {
    return sor_solve_poisson(
        mesh, phi, rho, dirichlet, omega_, max_iterations_, tolerance_);
}

ConjugateGradientLinearSolver::ConjugateGradientLinearSolver(
    size_t max_iterations,
    double tolerance
) : max_iterations_(max_iterations),
    tolerance_(tolerance) {}

bool ConjugateGradientLinearSolver::solve_poisson(
    const StructuredMesh2D& mesh,
    std::vector<double>& phi,
    const std::vector<double>& rho,
    const std::vector<char>& dirichlet
) const {
    const size_t size = mesh.nx * mesh.ny;
    if (mesh.nx < 3 || mesh.ny < 3 || phi.size() != size ||
        rho.size() != size || dirichlet.size() != size ||
        !std::isfinite(tolerance_) || tolerance_ <= 0.0 ||
        !valid_axis(mesh.x_m, mesh.nx, mesh.hx) ||
        !valid_axis(mesh.y_m, mesh.ny, mesh.hy)) {
        return false;
    }

    std::vector<Stencil> stencils(size);
    std::vector<double> solution(size, 0.0);
    std::vector<double> right_hand_side(size, 0.0);
    for (size_t j = 0; j < mesh.ny; ++j) {
        for (size_t i = 0; i < mesh.nx; ++i) {
            const size_t k = mesh.index(i, j);
            if (!std::isfinite(phi[k]) || !std::isfinite(rho[k])) return false;
            stencils[k] = make_stencil(mesh, i, j);
            if (dirichlet[k]) continue;

            solution[k] = phi[k];
            double source = -rho[k];
            for (size_t n = 0; n < stencils[k].count; ++n) {
                const size_t neighbor = stencils[k].neighbors[n];
                if (dirichlet[neighbor])
                    source += stencils[k].coefficients[n] * phi[neighbor];
            }
            right_hand_side[k] = stencils[k].control_area_m2 * source;
        }
    }

    const auto apply_operator = [&](const std::vector<double>& input,
                                    std::vector<double>& output) {
        for (size_t k = 0; k < size; ++k) {
            if (dirichlet[k]) {
                output[k] = input[k];
                continue;
            }
            double value = stencils[k].diagonal * input[k];
            for (size_t n = 0; n < stencils[k].count; ++n) {
                const size_t neighbor = stencils[k].neighbors[n];
                if (!dirichlet[neighbor])
                    value -= stencils[k].coefficients[n] * input[neighbor];
            }
            output[k] = stencils[k].control_area_m2 * value;
        }
    };
    const auto dot = [](const std::vector<double>& left,
                        const std::vector<double>& right) {
        double result = 0.0;
        for (size_t k = 0; k < left.size(); ++k)
            result += left[k] * right[k];
        return result;
    };

    std::vector<double> product(size, 0.0);
    apply_operator(solution, product);
    std::vector<double> residual(size);
    std::vector<double> preconditioned(size, 0.0);
    std::vector<double> direction(size, 0.0);
    for (size_t k = 0; k < size; ++k) {
        residual[k] = right_hand_side[k] - product[k];
        if (!dirichlet[k]) {
            const double diagonal =
                stencils[k].control_area_m2 * stencils[k].diagonal;
            if (!std::isfinite(diagonal) || diagonal <= 0.0) return false;
            preconditioned[k] = residual[k] / diagonal;
            direction[k] = preconditioned[k];
        }
    }

    const double rhs_norm = std::sqrt(dot(right_hand_side, right_hand_side));
    const double residual_tolerance = tolerance_ * std::max(1.0, rhs_norm);
    double residual_norm = std::sqrt(dot(residual, residual));
    if (!std::isfinite(residual_norm) || !std::isfinite(residual_tolerance))
        return false;
    if (residual_norm <= residual_tolerance) {
        for (size_t k = 0; k < size; ++k)
            if (!dirichlet[k]) phi[k] = solution[k];
        return true;
    }

    double residual_product = dot(residual, preconditioned);
    for (size_t iteration = 0; iteration < max_iterations_; ++iteration) {
        apply_operator(direction, product);
        const double denominator = dot(direction, product);
        if (!std::isfinite(denominator) || denominator <= 0.0 ||
            !std::isfinite(residual_product) || residual_product <= 0.0) {
            return false;
        }
        const double step = residual_product / denominator;
        for (size_t k = 0; k < size; ++k) {
            solution[k] += step * direction[k];
            residual[k] -= step * product[k];
        }
        residual_norm = std::sqrt(dot(residual, residual));
        if (!std::isfinite(residual_norm)) return false;
        if (residual_norm <= residual_tolerance) {
            for (size_t k = 0; k < size; ++k)
                if (!dirichlet[k]) phi[k] = solution[k];
            return true;
        }

        for (size_t k = 0; k < size; ++k) {
            if (dirichlet[k]) continue;
            const double diagonal =
                stencils[k].control_area_m2 * stencils[k].diagonal;
            preconditioned[k] = residual[k] / diagonal;
        }
        const double next_residual_product = dot(residual, preconditioned);
        if (!std::isfinite(next_residual_product) ||
            next_residual_product <= 0.0) {
            return false;
        }
        const double conjugacy = next_residual_product / residual_product;
        for (size_t k = 0; k < size; ++k)
            direction[k] = preconditioned[k] + conjugacy * direction[k];
        residual_product = next_residual_product;
    }
    return false;
}

bool sor_solve_poisson(
    const StructuredMesh2D& mesh,
    std::vector<double>& phi,
    const std::vector<double>& rho,
    const std::vector<char>& dirichlet,
    double omega,
    size_t max_iterations,
    double tolerance
) {
    const size_t size = mesh.nx * mesh.ny;
    if (mesh.nx < 3 || mesh.ny < 3 || phi.size() != size ||
        rho.size() != size || dirichlet.size() != size ||
        !(omega > 1.0 && omega < 2.0) ||
        !std::isfinite(tolerance) || tolerance <= 0.0 ||
        !valid_axis(mesh.x_m, mesh.nx, mesh.hx) ||
        !valid_axis(mesh.y_m, mesh.ny, mesh.hy)) {
        return false;
    }

    for (size_t iteration = 0; iteration < max_iterations; ++iteration) {
        double max_update = 0.0;
        for (size_t j = 0; j < mesh.ny; ++j) {
            for (size_t i = 0; i < mesh.nx; ++i) {
                const size_t k = mesh.index(i, j);
                if (dirichlet[k]) continue;

                double left = 0.0;
                double right = 0.0;
                double bottom = 0.0;
                double top = 0.0;
                double ax_left = 0.0;
                double ax_right = 0.0;
                double ay_bottom = 0.0;
                double ay_top = 0.0;

                if (i == 0) {
                    const double h = interval(mesh.x_m, mesh.hx, 0);
                    right = phi[mesh.index(i + 1, j)];
                    ax_right = 2.0 / (h * h);
                } else if (i + 1 == mesh.nx) {
                    const double h = interval(mesh.x_m, mesh.hx, i - 1);
                    left = phi[mesh.index(i - 1, j)];
                    ax_left = 2.0 / (h * h);
                } else {
                    const double h_left = interval(mesh.x_m, mesh.hx, i - 1);
                    const double h_right = interval(mesh.x_m, mesh.hx, i);
                    const double scale = 2.0 / (h_left + h_right);
                    left = phi[mesh.index(i - 1, j)];
                    right = phi[mesh.index(i + 1, j)];
                    ax_left = scale / h_left;
                    ax_right = scale / h_right;
                }

                if (j == 0) {
                    const double h = interval(mesh.y_m, mesh.hy, 0);
                    top = phi[mesh.index(i, j + 1)];
                    ay_top = 2.0 / (h * h);
                } else if (j + 1 == mesh.ny) {
                    const double h = interval(mesh.y_m, mesh.hy, j - 1);
                    bottom = phi[mesh.index(i, j - 1)];
                    ay_bottom = 2.0 / (h * h);
                } else {
                    const double h_bottom = interval(mesh.y_m, mesh.hy, j - 1);
                    const double h_top = interval(mesh.y_m, mesh.hy, j);
                    const double scale = 2.0 / (h_bottom + h_top);
                    bottom = phi[mesh.index(i, j - 1)];
                    top = phi[mesh.index(i, j + 1)];
                    ay_bottom = scale / h_bottom;
                    ay_top = scale / h_top;
                }

                const double denominator = ax_left + ax_right +
                                           ay_bottom + ay_top;
                const double rhs = ax_left * left + ax_right * right +
                                   ay_bottom * bottom + ay_top * top - rho[k];
                if (!std::isfinite(rhs) || !std::isfinite(denominator) ||
                    denominator <= 0.0) {
                    return false;
                }
                const double target = rhs / denominator;
                const double updated = (1.0 - omega) * phi[k] + omega * target;
                if (!std::isfinite(updated)) return false;
                max_update = std::max(max_update, std::abs(updated - phi[k]));
                phi[k] = updated;
            }
        }
        if (max_update < tolerance) return true;
    }
    return false;
}

}  
