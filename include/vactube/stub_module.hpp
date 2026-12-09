#pragma once
#include <string>
#include "vactube/physics_module.hpp"

namespace vactube {

class StubModule final : public PhysicsModule {
public:
    explicit StubModule(std::string n) : n_(std::move(n)) {}
    std::string name() const override { return n_; }
    void evaluate(const OperatingPoint&, Result&) const override {}
private:
    std::string n_;
};
}  
