#pragma once
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "vactube/electrode.hpp"
#include "vactube/geometry.hpp"
#include "vactube/physics_module.hpp"

namespace vactube {

struct DeviceConfig {
    std::string name = "unnamed";
    Geometry geometry;
    std::vector<Electrode> electrodes;      
    std::vector<std::string> modules;       
    double cathode_temperature_K = 1050.0;
    std::map<std::string, double> params;   

    void validate() const;  
};

using Jacobian = std::vector<std::vector<double>>;  

class Device {
public:
    explicit Device(DeviceConfig cfg);
    Device(const Device&) = delete;            
    Device& operator=(const Device&) = delete;
    Device(Device&&) = default;
    Device& operator=(Device&&) = default;

    Result evaluate(const OperatingPoint& op) const;
    
    Jacobian jacobian(const OperatingPoint& op, double step_V = 1e-4) const;
    Jacobian jacobian_fd(const OperatingPoint& op, double step_V = 1e-4) const;   
    Jacobian jacobian_analytic(const OperatingPoint& op) const;                    
    
    std::string jacobian_method() const;

    
    
    std::vector<std::vector<double>> capacitance_matrix(const OperatingPoint& op) const;

    
    
    OperatingPoint make_op(const std::map<std::string, double>& voltages) const;
    double current(const Result& res, const std::string& name) const;  

    int electrode_index(const std::string& name) const;  
    int electrode_index(Role role) const;                
    const DeviceConfig& config() const { return cfg_; }

private:
    DeviceConfig cfg_;
    std::vector<std::unique_ptr<PhysicsModule>> modules_;
    bool has_grid_interception_ = false;  
};

}  
