#pragma once
#include <string>
#include "vactube/material.hpp"

namespace vactube {

enum class Role { Cathode, Heater, Grid, Screen, Suppressor, Anode };

struct Electrode {
    std::string name;
    Role role = Role::Grid;
    Material material;
};

}  
