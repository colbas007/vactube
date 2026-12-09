#include <nanobind/nanobind.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include "vactube/device.hpp"
#include "vactube/electrostatics.hpp"
#include "vactube/registry.hpp"

namespace nb = nanobind;
using namespace vactube;

NB_MODULE(_core, m) {
    m.doc() = "vactube: физическая модель электронных ламп (ядро)";

    nb::enum_<Role>(m, "Role")
        .value("Cathode", Role::Cathode).value("Heater", Role::Heater).value("Grid", Role::Grid)
        .value("Screen", Role::Screen).value("Suppressor", Role::Suppressor).value("Anode", Role::Anode);
    nb::enum_<GeometryType>(m, "GeometryType")
        .value("Planar", GeometryType::Planar).value("Cylindrical", GeometryType::Cylindrical);

    nb::class_<Material>(m, "Material")
        .def(nb::init<>())
        .def_rw("name", &Material::name)
        .def_rw("work_function_eV", &Material::work_function_eV)
        .def_rw("richardson_lambda", &Material::richardson_lambda)
        .def_rw("secondary_yield_max", &Material::secondary_yield_max)
        .def_rw("secondary_e_max_eV", &Material::secondary_e_max_eV)
        .def_rw("thermal_conductivity", &Material::thermal_conductivity);

    nb::class_<GridGeometry>(m, "GridGeometry")
        .def(nb::init<>())
        .def_rw("pitch_m", &GridGeometry::pitch_m)
        .def_rw("wire_radius_m", &GridGeometry::wire_radius_m);

    nb::class_<ElectrodePlane>(m, "ElectrodePlane")
        .def(nb::init<>())
        .def_rw("electrode", &ElectrodePlane::electrode)
        .def_rw("x_m", &ElectrodePlane::x_m)
        .def_rw("grid", &ElectrodePlane::grid);

    nb::class_<Geometry>(m, "Geometry")
        .def(nb::init<>())
        .def_rw("type", &Geometry::type)
        .def_rw("cathode_area_m2", &Geometry::cathode_area_m2)
        .def_rw("d_cathode_grid_m", &Geometry::d_cathode_grid_m)
        .def_rw("d_grid_anode_m", &Geometry::d_grid_anode_m)
        .def_rw("grid", &Geometry::grid)
        .def_rw("planes", &Geometry::planes);

    nb::class_<Electrode>(m, "Electrode")
        .def(nb::init<>())
        .def_rw("name", &Electrode::name)
        .def_rw("role", &Electrode::role)
        .def_rw("material", &Electrode::material);

    nb::class_<DeviceConfig>(m, "DeviceConfig")
        .def(nb::init<>())
        .def_rw("name", &DeviceConfig::name)
        .def_rw("geometry", &DeviceConfig::geometry)
        .def_rw("electrodes", &DeviceConfig::electrodes)
        .def_rw("modules", &DeviceConfig::modules)
        .def_rw("cathode_temperature_K", &DeviceConfig::cathode_temperature_K)
        .def_rw("params", &DeviceConfig::params)
        .def("validate", &DeviceConfig::validate);

    nb::class_<OperatingPoint>(m, "OperatingPoint")
        .def(nb::init<>())
        .def_rw("v", &OperatingPoint::v)
        .def_rw("cathode_temperature_K", &OperatingPoint::cathode_temperature_K)
        .def_rw("heater_power_W", &OperatingPoint::heater_power_W)
        .def_rw("age_s", &OperatingPoint::age_s);

    nb::class_<Result>(m, "Result")
        .def_ro("i", &Result::i)
        .def_ro("electrode_names", &Result::electrode_names)
        .def_ro("c", &Result::c)
        .def_ro("diagnostics", &Result::diagnostics)
        .def("current", &Result::current)
        .def("__getitem__", [](const Result& r, size_t idx) { return r.i[idx]; })
        .def("__getitem__", [](const Result& r, const std::string& name) { return r.current(name); });

    nb::class_<Device>(m, "Device")
        .def(nb::init<DeviceConfig>())
        .def("evaluate", &Device::evaluate)
        .def("jacobian", &Device::jacobian, nb::arg("op"), nb::arg("step_V") = 1e-4)
        .def("jacobian_method", &Device::jacobian_method)
        .def("electrode_index", nb::overload_cast<const std::string&>(&Device::electrode_index, nb::const_))
        .def("electrode_index", nb::overload_cast<Role>(&Device::electrode_index, nb::const_))
        .def("make_op", &Device::make_op)
        .def("config", nb::overload_cast<>(&Device::config, nb::const_),
             nb::rv_policy::reference_internal)
        
        .def("op", [](const Device& d, nb::kwargs kwargs) {
            std::map<std::string, double> voltages;
            double temperature_K = 0.0;
            for (auto const& kv : kwargs) {
                std::string key = nb::cast<std::string>(kv.first);
                if (key == "T") {
                    temperature_K = nb::cast<double>(kv.second);
                    continue;
                }
                voltages.emplace(std::move(key), nb::cast<double>(kv.second));
            }
            OperatingPoint op = d.make_op(voltages);
            op.cathode_temperature_K = temperature_K;
            return op;
        })
        .def("capacitance_matrix", &Device::capacitance_matrix)
        .def("current", [](const Device& d, const Result& res, const std::string& name) {
            return d.current(res, name);
        });

    m.def("available_modules", [] { return Registry::instance().names(); });
    m.def("amplification_factor_planar", &amplification_factor_planar);
}
