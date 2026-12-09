#pragma once
#include <map>
#include <string>
#include <vector>

namespace vactube {

struct DeviceConfig;  


struct OperatingPoint {
    std::vector<double> v;
    double cathode_temperature_K = 0.0;  
    double heater_power_W = 0.0;         
    double age_s = 0.0;                   
};




struct Result {
    std::vector<double> i;                         
    std::vector<std::string> electrode_names;      
    std::vector<std::vector<double>> c;            
    std::map<std::string, double> diagnostics;

    double current(const std::string& name) const; 
};










struct JacobianState {
    size_t n = 0;                                            
    std::map<std::string, std::vector<double>> jac_diagnostics;  
    std::vector<std::vector<double>> dI;                     

    JacobianState() = default;
    explicit JacobianState(size_t n_)
        : n(n_), dI(n_, std::vector<double>(n_, 0.0)) {}
};





class PhysicsModule {
public:
    virtual ~PhysicsModule() = default;
    virtual std::string name() const = 0;
    virtual void configure(const DeviceConfig&) {}
    virtual void evaluate(const OperatingPoint& op, Result& res) const = 0;
    virtual std::vector<std::string> requires_keys() const { return {}; }
    virtual std::vector<std::string> provides_keys() const { return {}; }

    
    virtual bool has_analytic_jacobian() const { return false; }
    
    
    
    
    virtual void propagate_jacobian(const OperatingPoint& [[maybe_unused]] op,
                                    const Result& [[maybe_unused]] res,
                                    JacobianState& [[maybe_unused]] state) const {}
};

}  
