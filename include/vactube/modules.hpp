#pragma once
#include "vactube/registry.hpp"



namespace vactube {
void register_thermionic_emission(Registry&);
void register_electrostatics_l0(Registry&);
void register_electrostatics_planes(Registry&);
void register_schottky(Registry&);
void register_field_emission(Registry&);
void register_space_charge_l0(Registry&);
void register_initial_velocity(Registry&);
void register_poisson_2d(Registry&);
void register_poisson_1d(Registry&);
void register_space_charge_2d(Registry&);
void register_grid_interception(Registry&);
void register_multigrid_distribution(Registry&);
void register_secondary_emission(Registry&);
void register_thermal(Registry&);
void register_capacitance(Registry&);
void register_transit_time(Registry&);
void register_noise(Registry&);
void register_degradation(Registry&);
}  
