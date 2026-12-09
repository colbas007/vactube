#pragma once
#include <string>

namespace vactube {


struct Material {
    std::string name = "unnamed";
    double work_function_eV   = 2.0;   
    double richardson_lambda  = 1.0;   
    double secondary_yield_max = 0.0;  
    double secondary_e_max_eV  = 0.0;  
    double thermal_conductivity = 0.0; 
};

}  
