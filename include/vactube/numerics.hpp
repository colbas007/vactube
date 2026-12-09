#pragma once

#include <cstddef>
#include <vector>

namespace vactube {

struct StructuredMesh2D {
    size_t nx = 0;
    size_t ny = 0;
    double hx = 0.0;
    double hy = 0.0;
    std::vector<double> x_m;
    std::vector<double> y_m;

    size_t index(size_t i, size_t j) const {
        return j * nx + i;
    }
};

StructuredMesh2D make_structured_mesh_2d(
    size_t nx,
    size_t ny,
    double width_m,
    double height_m
);

StructuredMesh2D make_nonuniform_mesh_2d(
    std::vector<double> x_m,
    std::vector<double> y_m
);

StructuredMesh2D make_refined_mesh_2d(
    size_t nx,
    size_t ny,
    double width_m,
    double height_m,
    double refinement_x_m,
    double stretch = 1.0
);

StructuredMesh2D make_refined_mesh_2d(
    size_t nx,
    size_t ny,
    double width_m,
    double height_m,
    std::vector<double> refinements_x_m,
    std::vector<double> refinements_y_m,
    double stretch = 1.0
);

class LinearSolver {
public:
    virtual ~LinearSolver() = default;

    virtual bool solve_poisson(
        const StructuredMesh2D& mesh,
        std::vector<double>& phi,
        const std::vector<double>& rho,
        const std::vector<char>& dirichlet
    ) const = 0;
};

class SorLinearSolver final : public LinearSolver {
public:
    SorLinearSolver(double omega, size_t max_iterations, double tolerance);

    bool solve_poisson(
        const StructuredMesh2D& mesh,
        std::vector<double>& phi,
        const std::vector<double>& rho,
        const std::vector<char>& dirichlet
    ) const override;

private:
    double omega_;
    size_t max_iterations_;
    double tolerance_;
};

class ConjugateGradientLinearSolver final : public LinearSolver {
public:
    ConjugateGradientLinearSolver(size_t max_iterations, double tolerance);

    bool solve_poisson(
        const StructuredMesh2D& mesh,
        std::vector<double>& phi,
        const std::vector<double>& rho,
        const std::vector<char>& dirichlet
    ) const override;

private:
    size_t max_iterations_;
    double tolerance_;
};

bool sor_solve_poisson(
    const StructuredMesh2D& mesh,
    std::vector<double>& phi,
    const std::vector<double>& rho,
    const std::vector<char>& dirichlet,
    double omega,
    size_t max_iterations,
    double tolerance
);

double solve_bisection_1d(
    double lower,
    double upper,
    const double tolerance,
    const int max_iterations,
    double (*function)(double)
);

}  
