#include "vactube/device.hpp"
#include "vactube/constants.hpp"
#include "vactube/modules.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace vactube {
namespace {

double vector_norm(const std::vector<double>& values) {
    double scale = 0.0;
    for (double value : values)
        scale = std::max(scale, std::abs(value));
    if (scale == 0.0) return 0.0;

    double sum = 0.0;
    for (double value : values) {
        const double scaled = value / scale;
        sum += scaled * scaled;
    }
    return scale * std::sqrt(sum);
}

std::vector<double> solve_dense(
    std::vector<std::vector<double>> matrix,
    std::vector<double> rhs
) {
    const size_t size = rhs.size();
    for (size_t column = 0; column < size; ++column) {
        size_t pivot = column;
        for (size_t row = column + 1; row < size; ++row)
            if (std::abs(matrix[row][column]) >
                std::abs(matrix[pivot][column]))
                pivot = row;

        if (!std::isfinite(matrix[pivot][column]) ||
            matrix[pivot][column] == 0.0)
            throw std::runtime_error(
                "poisson_1d: singular Newton system");

        std::swap(matrix[column], matrix[pivot]);
        std::swap(rhs[column], rhs[pivot]);
        for (size_t row = column + 1; row < size; ++row) {
            const double factor =
                matrix[row][column] / matrix[column][column];
            matrix[row][column] = 0.0;
            for (size_t j = column + 1; j < size; ++j)
                matrix[row][j] -= factor * matrix[column][j];
            rhs[row] -= factor * rhs[column];
        }
    }

    std::vector<double> solution(size, 0.0);
    for (size_t row = size; row-- > 0;) {
        double value = rhs[row];
        for (size_t column = row + 1; column < size; ++column)
            value -= matrix[row][column] * solution[column];
        solution[row] = value / matrix[row][row];
        if (!std::isfinite(solution[row]))
            throw std::runtime_error(
                "poisson_1d: Newton solve produced a non-finite value");
    }
    return solution;
}

class Poisson1D final : public PhysicsModule {
public:
    std::string name() const override { return "poisson_1d"; }

    std::vector<std::string> requires_keys() const override {
        return {"I_sat"};
    }

    std::vector<std::string> provides_keys() const override {
        return {"I_cl", "I_k_unassigned"};
    }

    void configure(const DeviceConfig& cfg) override {
        area_ = cfg.geometry.cathode_area_m2;
        distance_ = cfg.geometry.d_cathode_grid_m + cfg.geometry.d_grid_anode_m;
        if (area_ <= 0.0 || distance_ <= 0.0)
            throw std::domain_error("poisson_1d: positive area and distance are required");
        sharpness_ = cfg.params.count("saturation_sharpness")
            ? cfg.params.at("saturation_sharpness") : 4.0;
        if (sharpness_ <= 0.0)
            throw std::domain_error("poisson_1d: saturation_sharpness must be positive");
        anode_index_ = find(cfg, Role::Anode);
        cathode_index_ = find(cfg, Role::Cathode);
    }

    void evaluate(const OperatingPoint& op, Result& res) const override {
        if (anode_index_ < 0 || cathode_index_ < 0)
            throw std::domain_error("poisson_1d: cathode and anode are required");

        double voltage = std::max(0.0, op.v[static_cast<size_t>(anode_index_)]);
        if (res.diagnostics.count("V_eff_s"))
            voltage = std::max(0.0, res.diagnostics.at("V_eff_s"));
        else if (res.diagnostics.count("V_eff"))
            voltage = std::max(0.0, res.diagnostics.at("V_eff"));

        const double perveance =
            (4.0 / 9.0) * constants::eps0 *
            std::sqrt(2.0 * constants::q / constants::me) *
            area_ / (distance_ * distance_);
        const double current_ratio =
            voltage > 0.0 ? solve_child_langmuir_ratio() : 0.0;
        const double I_cl =
            current_ratio * perveance * std::pow(voltage, 1.5);
        const double I_sat = res.diagnostics.at("I_sat");

        double I = I_cl;
        if (I_cl > 0.0 && I_sat > 0.0) {
            const double ratio = I_cl / I_sat;
            I = I_cl * std::pow(1.0 + std::pow(ratio, sharpness_), -1.0 / sharpness_);
        }
        res.diagnostics["I_cl"] = I_cl;
        res.diagnostics["I_k_unassigned"] = I;
    }

private:
    static double solve_child_langmuir_ratio() {
        constexpr size_t node_count = 64;
        constexpr size_t unknown_count = node_count;
        constexpr double poisson_coefficient = 4.0 / 9.0;
        constexpr double residual_tolerance = 1e-10;
        constexpr size_t max_iterations = 32;

        std::vector<double> x(node_count + 1, 0.0);
        std::vector<double> variables(unknown_count, 0.0);
        for (size_t i = 1; i <= node_count; ++i) {
            const double coordinate =
                static_cast<double>(i) / static_cast<double>(node_count);
            x[i] = coordinate * coordinate * coordinate;
            if (i < node_count)
                variables[i - 1] = std::pow(x[i], 4.0 / 3.0);
        }
        variables[node_count - 1] = 1.0;

        const auto evaluate = [&](const std::vector<double>& state,
                                  std::vector<std::vector<double>>* jacobian) {
            std::vector<double> potential(node_count + 1, 0.0);
            for (size_t i = 1; i < node_count; ++i)
                potential[i] = state[i - 1];
            potential[node_count] = 1.0;
            const double current_ratio = state[node_count - 1];
            std::vector<double> residual(unknown_count, 0.0);
            if (jacobian != nullptr)
                jacobian->assign(
                    unknown_count,
                    std::vector<double>(unknown_count, 0.0));

            for (size_t i = 1; i < node_count; ++i) {
                if (!std::isfinite(potential[i]) || potential[i] <= 0.0)
                    throw std::domain_error(
                        "poisson_1d: Newton iteration left the positive-potential domain");
                const double h_minus = x[i] - x[i - 1];
                const double h_plus = x[i + 1] - x[i];
                const double left = 2.0 / (h_minus * (h_minus + h_plus));
                const double right = 2.0 / (h_plus * (h_minus + h_plus));
                const double center = -left - right;
                const size_t row = i - 1;
                residual[row] =
                    left * potential[i - 1] +
                    center * potential[i] +
                    right * potential[i + 1] -
                    poisson_coefficient * current_ratio /
                        std::sqrt(potential[i]);

                if (jacobian != nullptr) {
                    if (i > 1)
                        (*jacobian)[row][i - 2] = left;
                    (*jacobian)[row][i - 1] =
                        center + poisson_coefficient * current_ratio /
                            (2.0 * std::pow(potential[i], 1.5));
                    if (i + 1 < node_count)
                        (*jacobian)[row][i] = right;
                    (*jacobian)[row][node_count - 1] =
                        -poisson_coefficient / std::sqrt(potential[i]);
                }
            }

            const double t1 = std::cbrt(x[1]);
            const double t2 = std::cbrt(x[2]);
            residual[node_count - 1] =
                2.0 * potential[1] / (t1 * t1 * t1) -
                potential[2] / (t2 * t2 * t2);
            if (jacobian != nullptr) {
                (*jacobian)[node_count - 1][0] =
                    2.0 / (t1 * t1 * t1);
                (*jacobian)[node_count - 1][1] =
                    -1.0 / (t2 * t2 * t2);
            }
            return residual;
        };

        std::vector<std::vector<double>> jacobian;
        for (size_t iteration = 0; iteration < max_iterations; ++iteration) {
            const std::vector<double> residual =
                evaluate(variables, &jacobian);
            const double residual_size = vector_norm(residual);
            if (residual_size < residual_tolerance) {
                const double current_ratio = variables.back();
                if (!std::isfinite(current_ratio) || current_ratio <= 0.0)
                    throw std::runtime_error(
                        "poisson_1d: computed current ratio is invalid");
                return current_ratio;
            }

            std::vector<double> rhs(residual.size(), 0.0);
            std::transform(
                residual.begin(), residual.end(), rhs.begin(),
                [](double value) { return -value; });
            const std::vector<double> step =
                solve_dense(jacobian, std::move(rhs));

            double relaxation = 1.0;
            bool accepted = false;
            while (relaxation >= 1e-10) {
                std::vector<double> candidate = variables;
                for (size_t i = 0; i < candidate.size(); ++i)
                    candidate[i] += relaxation * step[i];
                if (std::isfinite(candidate.back()) && candidate.back() > 0.0) {
                    bool positive_potential = true;
                    for (size_t i = 0; i + 1 < candidate.size(); ++i)
                        positive_potential =
                            positive_potential && std::isfinite(candidate[i]) &&
                            candidate[i] > 0.0;
                    if (positive_potential) {
                        const double candidate_size =
                            vector_norm(evaluate(candidate, nullptr));
                        if (candidate_size < residual_size) {
                            variables = std::move(candidate);
                            accepted = true;
                            break;
                        }
                    }
                }
                relaxation *= 0.5;
            }
            if (!accepted)
                throw std::runtime_error(
                    "poisson_1d: damped Newton iteration did not decrease the residual");
        }
        throw std::runtime_error(
            "poisson_1d: Newton iteration did not converge");
    }

    static int find(const DeviceConfig& cfg, Role role) {
        for (size_t i = 0; i < cfg.electrodes.size(); ++i)
            if (cfg.electrodes[i].role == role) return static_cast<int>(i);
        return -1;
    }

    int anode_index_ = -1;
    int cathode_index_ = -1;
    double area_ = 0.0;
    double distance_ = 1.0;
    double sharpness_ = 4.0;
};

}  

void register_poisson1d(Registry& r) {
    r.add("poisson_1d", [] { return std::make_unique<Poisson1D>(); });
}

void register_poisson_1d(Registry& r) {
    register_poisson1d(r);
}

}  
