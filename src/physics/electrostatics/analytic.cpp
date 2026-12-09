#include "vactube/electrostatics.hpp"
#include <cmath>
#include <stdexcept>
#include "vactube/constants.hpp"

namespace vactube {

double amplification_factor_planar(const Geometry& g) {
    const double p = g.grid.pitch_m, r = g.grid.wire_radius_m;
    if (p <= 0.0 || r <= 0.0 || g.d_grid_anode_m <= 0.0)
        throw std::invalid_argument("grid geometry (pitch, wire radius, d_grid_anode) must be > 0");
    const double L = std::log(p / (2.0 * constants::pi * r));
    if (L <= 0.0) throw std::invalid_argument("wire too thick for the analytic formula (need r << p)");
    return 2.0 * constants::pi * g.d_grid_anode_m / (p * L);
}

}  
