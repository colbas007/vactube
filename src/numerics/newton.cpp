
#include "vactube/numerics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace vactube {

double solve_bisection_1d(
    double lower,
    double upper,
    const double tolerance,
    const int max_iterations,
    double (*function)(double)
) {
    double flo = function(lower);
    double fhi = function(upper);
    if (!std::isfinite(flo) || !std::isfinite(fhi) ||
        flo * fhi > 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        const double midpoint = 0.5 * (lower + upper);
        const double fmid = function(midpoint);
        if (std::abs(fmid) <= tolerance ||
            std::abs(upper - lower) <= tolerance) {
            return midpoint;
        }
        if (flo * fmid <= 0.0) {
            upper = midpoint;
            fhi = fmid;
        } else {
            lower = midpoint;
            flo = fmid;
        }
    }
    return 0.5 * (lower + upper);
}

}  
