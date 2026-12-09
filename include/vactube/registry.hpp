#pragma once
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include "vactube/physics_module.hpp"

namespace vactube {

class Registry {
public:
    using Factory = std::function<std::unique_ptr<PhysicsModule>()>;
    static Registry& instance();  

    void add(const std::string& name, Factory f);
    std::unique_ptr<PhysicsModule> create(const std::string& name) const;
    std::vector<std::string> names() const;

private:
    std::map<std::string, Factory> factories_;
};

}  
