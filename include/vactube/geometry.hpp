#pragma once

#include <string>
#include <vector>

namespace vactube {

enum class GeometryType { Planar, Cylindrical };


struct GridGeometry {
    double pitch_m       = 0.0;  
    double wire_radius_m = 0.0;  
};

struct ElectrodePlane {
    std::string electrode;
    double x_m = 0.0;
    GridGeometry grid;
};



struct Geometry {
    GeometryType type = GeometryType::Planar;
    double cathode_area_m2   = 0.0;
    double d_cathode_grid_m  = 0.0;
    double d_grid_anode_m    = 0.0;
    GridGeometry grid;
    std::vector<ElectrodePlane> planes;

    double d_cathode_anode_m() const { return d_cathode_grid_m + d_grid_anode_m; }
};

}  
