
#include "vactube/numerics.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace vactube {
namespace {

std::vector<double> refined_axis(
    size_t count,
    double extent,
    std::vector<double> refinements,
    double stretch
) {
    std::sort(refinements.begin(), refinements.end());
    for (double point : refinements) {
        if (!std::isfinite(point) || point <= 0.0 || point >= extent)
            throw std::invalid_argument("refined_axis: refinement points must be inside the domain");
    }
    if (std::adjacent_find(refinements.begin(), refinements.end()) != refinements.end())
        throw std::invalid_argument("refined_axis: refinement points must be unique");

    std::vector<double> boundaries;
    boundaries.reserve(refinements.size() + 2);
    boundaries.push_back(0.0);
    boundaries.insert(boundaries.end(), refinements.begin(), refinements.end());
    boundaries.push_back(extent);
    const size_t segment_count = boundaries.size() - 1;
    const size_t interval_count = count - 1;
    if (interval_count < 2 * segment_count)
        throw std::invalid_argument("refined_axis: too few nodes for requested refinement points");

    std::vector<size_t> intervals(segment_count, 2);
    const size_t remaining = interval_count - 2 * segment_count;
    std::vector<double> remainders(segment_count, 0.0);
    size_t allocated = 0;
    for (size_t segment = 0; segment < segment_count; ++segment) {
        const double fraction =
            (boundaries[segment + 1] - boundaries[segment]) / extent;
        const double exact = static_cast<double>(remaining) * fraction;
        const size_t whole = static_cast<size_t>(std::floor(exact));
        intervals[segment] += whole;
        remainders[segment] = exact - static_cast<double>(whole);
        allocated += whole;
    }
    std::vector<size_t> order(segment_count);
    std::iota(order.begin(), order.end(), size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](size_t left, size_t right) {
        return remainders[left] > remainders[right];
    });
    for (size_t i = 0; i < remaining - allocated; ++i)
        ++intervals[order[i]];

    const double normalization = stretch > 0.0 ? std::tanh(stretch) : 1.0;
    const auto mapped_fraction = [stretch, normalization](size_t index, size_t steps) {
        const double fraction = static_cast<double>(index) / static_cast<double>(steps);
        if (stretch == 0.0) return fraction;
        return 0.5 + 0.5 * std::tanh(stretch * (2.0 * fraction - 1.0)) /
                         normalization;
    };

    std::vector<double> coordinates;
    coordinates.reserve(count);
    coordinates.push_back(0.0);
    for (size_t segment = 0; segment < segment_count; ++segment) {
        const double start = boundaries[segment];
        const double end = boundaries[segment + 1];
        const size_t steps = intervals[segment];
        for (size_t i = 1; i <= steps; ++i) {
            coordinates.push_back(
                i == steps
                    ? end
                    : start + (end - start) * mapped_fraction(i, steps));
        }
    }
    return coordinates;
}

}  

StructuredMesh2D make_structured_mesh_2d(
    size_t nx,
    size_t ny,
    double width_m,
    double height_m
) {
    if (nx < 3 || ny < 3 || !std::isfinite(width_m) ||
        !std::isfinite(height_m) || width_m <= 0.0 || height_m <= 0.0) {
        throw std::invalid_argument("make_structured_mesh_2d: invalid mesh dimensions");
    }
    std::vector<double> x_m(nx);
    std::vector<double> y_m(ny);
    for (size_t i = 0; i < nx; ++i)
        x_m[i] = width_m * static_cast<double>(i) / static_cast<double>(nx - 1);
    for (size_t j = 0; j < ny; ++j)
        y_m[j] = height_m * static_cast<double>(j) / static_cast<double>(ny - 1);
    return make_nonuniform_mesh_2d(std::move(x_m), std::move(y_m));
}

StructuredMesh2D make_nonuniform_mesh_2d(
    std::vector<double> x_m,
    std::vector<double> y_m
) {
    if (x_m.size() < 3 || y_m.size() < 3)
        throw std::invalid_argument("make_nonuniform_mesh_2d: at least three nodes per axis are required");
    for (const std::vector<double>* axis : {&x_m, &y_m}) {
        if (!std::all_of(axis->begin(), axis->end(), [](double value) {
                return std::isfinite(value);
            })) {
            throw std::invalid_argument("make_nonuniform_mesh_2d: coordinates must be finite");
        }
        for (size_t i = 1; i < axis->size(); ++i) {
            if ((*axis)[i] <= (*axis)[i - 1])
                throw std::invalid_argument("make_nonuniform_mesh_2d: coordinates must increase strictly");
        }
    }

    StructuredMesh2D mesh;
    mesh.nx = x_m.size();
    mesh.ny = y_m.size();
    mesh.hx = (x_m.back() - x_m.front()) / static_cast<double>(mesh.nx - 1);
    mesh.hy = (y_m.back() - y_m.front()) / static_cast<double>(mesh.ny - 1);
    mesh.x_m = std::move(x_m);
    mesh.y_m = std::move(y_m);
    return mesh;
}

StructuredMesh2D make_refined_mesh_2d(
    size_t nx,
    size_t ny,
    double width_m,
    double height_m,
    double refinement_x_m,
    double stretch
) {
    return make_refined_mesh_2d(
        nx, ny, width_m, height_m, {refinement_x_m}, {}, stretch);
}

StructuredMesh2D make_refined_mesh_2d(
    size_t nx,
    size_t ny,
    double width_m,
    double height_m,
    std::vector<double> refinements_x_m,
    std::vector<double> refinements_y_m,
    double stretch
) {
    if (nx < 3 || ny < 3 || !std::isfinite(width_m) ||
        !std::isfinite(height_m) || !std::isfinite(stretch) ||
        width_m <= 0.0 || height_m <= 0.0 || stretch < 0.0) {
        throw std::invalid_argument("make_refined_mesh_2d: invalid dimensions or refinement point");
    }
    if (nx < 2 * (refinements_x_m.size() + 1) + 1 ||
        ny < 2 * (refinements_y_m.size() + 1) + 1) {
        throw std::invalid_argument("make_refined_mesh_2d: too few nodes for refinement points");
    }
    std::vector<double> x_m = refined_axis(
        nx, width_m, std::move(refinements_x_m), stretch);
    std::vector<double> y_m;
    if (refinements_y_m.empty()) {
        y_m.resize(ny);
        for (size_t j = 0; j < ny; ++j)
            y_m[j] = height_m * static_cast<double>(j) / static_cast<double>(ny - 1);
    } else {
        y_m = refined_axis(ny, height_m, std::move(refinements_y_m), stretch);
    }
    return make_nonuniform_mesh_2d(std::move(x_m), std::move(y_m));
}

}  
