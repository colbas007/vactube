
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "vactube/constants.hpp"
#include "vactube/device.hpp"
#include "vactube/electrostatics.hpp"
#include "vactube/numerics.hpp"

using namespace vactube;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); ++failures; } } while (0)
#define CHECK_NEAR(a, b, rel) CHECK(std::fabs((a) - (b)) <= (rel) * std::fabs(b))


static DeviceConfig make_triode() {
    DeviceConfig c;
    c.name = "test_triode";
    c.geometry.cathode_area_m2  = 1.0e-4;
    c.geometry.d_cathode_grid_m = 3.0e-4;
    c.geometry.d_grid_anode_m   = 1.5e-3;
    c.geometry.grid.pitch_m       = 2.0e-4;
    c.geometry.grid.wire_radius_m = 2.0e-5;
    Material ox; ox.name = "oxide"; ox.work_function_eV = 1.5;
    c.electrodes = {{"K", Role::Cathode, ox}, {"G", Role::Grid, {}}, {"A", Role::Anode, {}}};
    c.modules = {"electrostatics_l0", "thermionic_emission", "space_charge_l0"};
    c.cathode_temperature_K = 1050.0;
    return c;
}

int main() {
    
    {
        const auto solve_error = [](const StructuredMesh2D& mesh,
                                    const LinearSolver& solver,
                                    std::vector<double>& solution) {
            std::vector<double> phi(mesh.nx * mesh.ny, 0.0);
            std::vector<double> rho(mesh.nx * mesh.ny, 0.0);
            std::vector<char> fixed(mesh.nx * mesh.ny, 0);
            const double pi = std::acos(-1.0);
            for (size_t j = 0; j < mesh.ny; ++j) {
                for (size_t i = 0; i < mesh.nx; ++i) {
                    const double x = mesh.x_m[i];
                    const double y = mesh.y_m[j];
                    const size_t k = mesh.index(i, j);
                    phi[k] = std::sin(pi * x) * std::sin(pi * y);
                    rho[k] = -2.0 * pi * pi * phi[k];
                    fixed[k] = (i == 0 || j == 0 ||
                                i + 1 == mesh.nx || j + 1 == mesh.ny);
                }
            }
            CHECK(solver.solve_poisson(mesh, phi, rho, fixed));
            double max_error = 0.0;
            for (size_t j = 1; j + 1 < mesh.ny; ++j) {
                for (size_t i = 1; i + 1 < mesh.nx; ++i) {
                    const double x = mesh.x_m[i];
                    const double y = mesh.y_m[j];
                    max_error = std::max(max_error,
                        std::abs(phi[mesh.index(i, j)] -
                                 std::sin(pi * x) * std::sin(pi * y)));
                }
            }
            solution = std::move(phi);
            return max_error;
        };
        const SorLinearSolver uniform_coarse_solver(1.73, 10000, 1e-10);
        const SorLinearSolver uniform_fine_solver(1.85, 10000, 1e-10);
        std::vector<double> uniform_coarse_solution;
        std::vector<double> uniform_fine_solution;
        const double coarse_error = solve_error(
            make_structured_mesh_2d(21, 21, 1.0, 1.0), uniform_coarse_solver,
            uniform_coarse_solution);
        const double fine_error = solve_error(
            make_structured_mesh_2d(41, 41, 1.0, 1.0), uniform_fine_solver,
            uniform_fine_solution);
        CHECK(coarse_error / fine_error > 3.5);
        CHECK(coarse_error / fine_error < 4.5);

        const auto refined_mesh = make_refined_mesh_2d(21, 21, 1.0, 1.0, 0.3);
        const auto refined_fine_mesh = make_refined_mesh_2d(41, 41, 1.0, 1.0, 0.3);
        const auto grid_node = std::find(
            refined_mesh.x_m.begin(), refined_mesh.x_m.end(), 0.3);
        CHECK(grid_node != refined_mesh.x_m.end());
        if (grid_node != refined_mesh.x_m.end()) {
            const size_t grid_index = static_cast<size_t>(
                std::distance(refined_mesh.x_m.begin(), grid_node));
            CHECK(refined_mesh.x_m[1] - refined_mesh.x_m[0] < refined_mesh.hx);
            CHECK(refined_mesh.x_m[grid_index] -
                  refined_mesh.x_m[grid_index - 1] < refined_mesh.hx);
            CHECK(refined_mesh.x_m[grid_index + 1] -
                  refined_mesh.x_m[grid_index] < refined_mesh.hx);
        }
        const SorLinearSolver refined_solver(1.45, 10000, 1e-10);
        std::vector<double> refined_coarse_solution;
        std::vector<double> refined_fine_solution;
        const double refined_coarse_error = solve_error(
            refined_mesh, refined_solver, refined_coarse_solution);
        const double refined_fine_error = solve_error(
            refined_fine_mesh, refined_solver, refined_fine_solution);
        CHECK(refined_coarse_error / refined_fine_error > 3.2);
        CHECK(refined_coarse_error / refined_fine_error < 4.8);

        const ConjugateGradientLinearSolver cg_solver(10000, 1e-10);
        std::vector<double> cg_coarse_solution;
        std::vector<double> cg_fine_solution;
        const double cg_coarse_error = solve_error(
            refined_mesh, cg_solver, cg_coarse_solution);
        const double cg_fine_error = solve_error(
            refined_fine_mesh, cg_solver, cg_fine_solution);
        CHECK(cg_coarse_error / cg_fine_error > 3.2);
        CHECK(cg_coarse_error / cg_fine_error < 4.8);
        double solver_difference = 0.0;
        for (size_t k = 0; k < refined_coarse_solution.size(); ++k)
            solver_difference = std::max(
                solver_difference,
                std::abs(refined_coarse_solution[k] - cg_coarse_solution[k]));
        CHECK(solver_difference < 1e-8);

        const auto wire_mesh = make_refined_mesh_2d(
            31, 11, 1.0, 0.5,
            std::vector<double>{0.28, 0.3, 0.32},
            std::vector<double>{0.1});
        for (double landmark : {0.28, 0.3, 0.32})
            CHECK(std::find(wire_mesh.x_m.begin(), wire_mesh.x_m.end(), landmark) !=
                  wire_mesh.x_m.end());
        CHECK(std::find(wire_mesh.y_m.begin(), wire_mesh.y_m.end(), 0.1) !=
              wire_mesh.y_m.end());
    }

    
    {
        Device d(make_triode());
        OperatingPoint a{{0, -1, 250}, 1000.0}, b{{0, -1, 250}, 1100.0};
        CHECK(d.evaluate(b).diagnostics.at("I_sat") > d.evaluate(a).diagnostics.at("I_sat"));
    }
    
    {
        auto cfg = make_triode();
        cfg.cathode_temperature_K = 1400.0;  
        Device d(cfg);
        const double mu = amplification_factor_planar(cfg.geometry);
        const double P = (4.0 / 9.0) * constants::eps0 * std::sqrt(2 * constants::q / constants::me) *
                         cfg.geometry.cathode_area_m2 / std::pow(cfg.geometry.d_cathode_grid_m, 2);
        const double Va = 100.0;
        const double expect = P * std::pow(Va / mu, 1.5);
        auto r = d.evaluate({{0, 0, Va}, 0.0});
        CHECK_NEAR(r.i[2], expect, 0.02);
    }
    
    {
        Device d(make_triode());
        auto r = d.evaluate({{0, -1, 250}, 0.0});
        CHECK(std::fabs(r.i[0] + r.i[1] + r.i[2]) < 1e-15);
        CHECK(r.i[2] > 0.0 && r.i[0] < 0.0);
    }
    
    {
        Device d(make_triode());
        OperatingPoint op{{0, -1, 250}, 0.0};
        auto J = d.jacobian(op);
        CHECK(J[2][1] > 0.0);  
        CHECK(J[2][2] > 0.0);  
        const double mu = d.evaluate(op).diagnostics.at("mu");
        CHECK_NEAR(J[2][1] / J[2][2], mu, 0.05);  
    }
    
    
    {
        auto cfg = make_triode();
        cfg.modules = {"space_charge_l0"};  
        bool threw = false;
        std::string what;
        try {
            Device d(cfg);
        } catch (const std::invalid_argument& e) {
            threw = true;
            what = e.what();
        }
        CHECK(threw);
        CHECK(what.find("space_charge_l0") != std::string::npos);
        CHECK(what.find("I_sat") != std::string::npos);
    }
    
    {
        auto cfg = make_triode();  
        Device d(cfg);             
        CHECK(d.evaluate({{0, -1, 250}, 0.0}).i[2] > 0.0);
    }
    
    
    {
        auto cfg = make_triode();
        cfg.cathode_temperature_K = 1400.0;  
        Device d(cfg);
        const double mu = amplification_factor_planar(cfg.geometry);
        const double P = (4.0 / 9.0) * constants::eps0 * std::sqrt(2 * constants::q / constants::me) *
                         cfg.geometry.cathode_area_m2 / std::pow(cfg.geometry.d_cathode_grid_m, 2);
        const double Va = 100.0;
        const double expect = P * std::pow(Va / mu, 1.5);
        auto r = d.evaluate({{0, 0, Va}, 0.0});
        CHECK(std::fabs(r.diagnostics.at("V_eff") - Va / mu) < 1e-15);
        CHECK_NEAR(r.i[2], expect, 1e-12);
    }
    
    {
        Device d(make_triode());
        auto r = d.evaluate({{0, -1, 250}, 0.0});
        CHECK(r.diagnostics.count("I_k_unassigned") > 0);
        CHECK_NEAR(r.diagnostics.at("I_k_unassigned"), r.i[2], 1e-15);
        CHECK(std::fabs(r.i[0] + r.i[1] + r.i[2]) < 1e-15);
        CHECK(r.i[2] > 0.0 && r.i[0] < 0.0);
    }
    
    {
        Device d(make_triode());
        OperatingPoint op = d.make_op({{"G", -1.0}, {"A", 250.0}});
        CHECK(op.v[d.electrode_index("G")] == -1.0);
        CHECK(op.v[d.electrode_index("A")] == 250.0);
        CHECK(op.v[d.electrode_index("K")] == 0.0);
        bool threw = false;
        try {
            d.make_op({{"X", 1.0}});
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        CHECK(threw);  
        auto r = d.evaluate(op);
        CHECK_NEAR(d.current(r, "A"), r.i[2], 0.0);
        CHECK_NEAR(r.current("A"), r.i[2], 0.0);
        threw = false;
        try {
            r.current("X");
        } catch (const std::out_of_range&) {
            threw = true;
        }
        CHECK(threw);
    }
    
    {
        auto expect_throw = [](DeviceConfig cfg, const std::string& what_substr) {
            bool threw = false;
            std::string what;
            try {
                Device d(cfg);
            } catch (const std::invalid_argument& e) {
                threw = true;
                what = e.what();
            }
            CHECK(threw);
            CHECK(what.find(what_substr) != std::string::npos);
        };

        auto good = make_triode();

        auto bad = good; bad.geometry.cathode_area_m2 = 0.0;
        expect_throw(bad, "cathode_area_m2");
        bad = good; bad.geometry.d_cathode_grid_m = 0.0;
        expect_throw(bad, "d_cathode_grid_m");
        bad = good; bad.geometry.d_grid_anode_m = 0.0;
        expect_throw(bad, "d_grid_anode_m");
        bad = good; bad.cathode_temperature_K = 0.0;
        expect_throw(bad, "cathode_temperature_K");

        bad = good; bad.electrodes.clear();
        expect_throw(bad, "exactly one cathode");
        bad = good; bad.electrodes.push_back(bad.electrodes[0]);  
        expect_throw(bad, "exactly one cathode");

        bad = good;
        bad.electrodes = {bad.electrodes[0], bad.electrodes[1]};  
        expect_throw(bad, "at least one anode");

        bad = good; bad.electrodes[1].name = bad.electrodes[0].name;  
        expect_throw(bad, "duplicate electrode name");

        bad = good; bad.modules.push_back("no_such_module");
        expect_throw(bad, "unknown physics module");

        bad = good; bad.geometry.grid.wire_radius_m = 1.5e-4;  
        expect_throw(bad, "pitch_m");

        Device d(good);  
        CHECK(d.evaluate({{0, -1, 250}, 0.0}).i[2] > 0.0);
    }
    
    {
        Device d(make_triode());
        auto r = d.evaluate({{0, -1, 250}, 0.0});
        CHECK(r.c.empty());
        auto cm = d.capacitance_matrix({{0, -1, 250}, 0.0});
        CHECK(cm.empty());
        OperatingPoint op = d.make_op({{"G", -1.0}, {"A", 250.0}});
        CHECK(op.heater_power_W == 0.0);
        op.heater_power_W = 5.0;
        CHECK(op.heater_power_W == 5.0);
    }
    
    {
        
        Device d_old(make_triode());
        
        
        auto cfg_new = make_triode();
        cfg_new.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                           "thermionic_emission", "space_charge_l0"};
        Device d_new(cfg_new);

        
        auto r_old = d_old.evaluate({{0, -100, 0}, 0.0});
        const double isat_ref = r_old.diagnostics.at("I_sat");
        auto r1 = d_new.evaluate({{0, -100, 0}, 0.0});
        CHECK_NEAR(r1.diagnostics.at("dW_schottky_eV"), 0.0, 1e-15);
        CHECK_NEAR(r1.diagnostics.at("I_sat"), isat_ref, 1e-12);

        
        
        auto r2 = d_new.evaluate({{0, 300, 0}, 1050.0});
        CHECK_NEAR(r2.diagnostics.at("dW_schottky_eV"), 0.0379, 0.005);

        
        
        
        auto r3_old = d_old.evaluate({{0, 300, 0}, 1050.0});
        auto r3_new = d_new.evaluate({{0, 300, 0}, 1050.0});
        const double ratio = r3_new.diagnostics.at("I_sat") /
                             r3_old.diagnostics.at("I_sat");
        CHECK_NEAR(ratio, 1.52, 0.01);
    }
    
    {
        
        
        {
            auto cfg = make_triode();
            cfg.params["mu"] = 1.0;
            cfg.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                           "thermionic_emission", "space_charge_l0"};
            Device d(cfg);
            auto r = d.evaluate({{0, 400, 0}, 1050.0});
            CHECK(std::isfinite(r.diagnostics.at("V_eff_s")));
            CHECK_NEAR(r.diagnostics.at("V_eff_s"), 400.0, 1e-9);
        }
        
        
        {
            auto cfg = make_triode();
            cfg.cathode_temperature_K = 1400.0;
            cfg.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                           "thermionic_emission", "space_charge_l0"};
            Device d(cfg);
            const double T = 1400.0;
            const double s = 1.5 * constants::kB_eV * T;
            const double slope_expected = 1.0 / (constants::kB_eV * T);
            const int n = 11;
            double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
            double ys[n];
            for (int k = 0; k < n; ++k) {
                double x = -12.0 + 7.0 * k / (n - 1);  
                double V = x * s;
                auto r = d.evaluate({{0, V, 0}, T});
                double I = r.diagnostics.at("I_k_unassigned");
                CHECK(std::isfinite(I));
                CHECK(I > 0.0);
                ys[k] = std::log(I);
                sx += V; sy += ys[k]; sxx += V * V; sxy += V * ys[k];
            }
            const double slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
            const double intercept = (sy - slope * sx) / n;
            const double slope_rel_dev = std::fabs(slope - slope_expected) / std::fabs(slope_expected);
            std::printf("B2 tail slope: expected=%.6e 1/V, measured=%.6e 1/V, relative deviation=%.4f%%\n",
                        slope_expected, slope, 100.0 * slope_rel_dev);
            double max_dev = 0.0;
            for (int k = 0; k < n; ++k) {
                double xdim = -12.0 + 7.0 * k / (n - 1);  
                double V = xdim * s;
                max_dev = std::max(max_dev, std::fabs(ys[k] - (slope * V + intercept)));
            }
            CHECK(slope_rel_dev <= 0.01);  
            CHECK(max_dev < 0.02);  
        }
    }
    
    
    {
        auto cfg = make_triode();
        cfg.cathode_temperature_K = 2000.0;  
        Device d(cfg);
        const double mu = amplification_factor_planar(cfg.geometry);
        const double P = (4.0 / 9.0) * constants::eps0 * std::sqrt(2 * constants::q / constants::me) *
                         cfg.geometry.cathode_area_m2 / std::pow(cfg.geometry.d_cathode_grid_m, 2);
        const double Va = 100.0;
        const double expect = P * std::pow(Va / mu, 1.5);
        auto r = d.evaluate({{0, 0, Va}, 0.0});
        CHECK(std::fabs(r.i[2] - expect) <= 1e-9 * std::fabs(expect));
    }
    
    {
        
        Device d_ref(make_triode());
        auto r_ref = d_ref.evaluate({{0, -1, 250}, 0.0});
        const double I_k_ref = r_ref.diagnostics.at("I_k_unassigned");
        const double I_a_ref = r_ref.i[2];

        
        {
            auto cfg = make_triode();
            cfg.modules.push_back("grid_interception");
            cfg.params["f_geo"] = 0.0;
            cfg.params["gas_ion_coefficient"] = 0.0;
            cfg.params["grid_leak_S"] = 0.0;
            Device d(cfg);
            auto r = d.evaluate({{0, -1, 250}, 0.0});
            CHECK_NEAR(r.i[2], I_a_ref, 1e-12);
            CHECK_NEAR(r.i[1], 0.0, 1e-15);
            CHECK_NEAR(r.diagnostics.at("I_g_electron"), 0.0, 1e-15);
            CHECK_NEAR(r.diagnostics.at("I_g_ion"), 0.0, 1e-15);
            CHECK_NEAR(r.diagnostics.at("I_g_leak"), 0.0, 1e-15);
            CHECK(std::fabs(r.i[0] + r.i[1] + r.i[2]) < 1e-15);
            CHECK_NEAR(r.i[2] + r.diagnostics.at("I_g_electron"), I_k_ref, 1e-12);
        }
        
        {
            auto cfg_new = make_triode();
            cfg_new.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                               "thermionic_emission", "space_charge_l0", "grid_interception"};
            cfg_new.params["grid_gate_v_s_V"] = 0.1;
            Device d_new(cfg_new);
            auto r_new = d_new.evaluate({{0, -2, 300}, 1050.0});

            auto cfg_ref = make_triode();
            cfg_ref.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                               "thermionic_emission", "space_charge_l0"};
            cfg_ref.params["grid_gate_v_s_V"] = 0.1;
            Device d_ref(cfg_ref);
            auto r_ref2 = d_ref.evaluate({{0, -2, 300}, 1050.0});
            const double I_k = r_ref2.diagnostics.at("I_k_unassigned");

            CHECK(I_k > 0.0);
            CHECK(r_new.diagnostics.at("I_g_electron") < 1e-6 * I_k);
            CHECK(std::fabs(r_new.i[0] + r_new.i[1] + r_new.i[2]) < 1e-15);
        }
        
        {
            auto cfg_new = make_triode();
            cfg_new.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                               "thermionic_emission", "space_charge_l0", "grid_interception"};
            cfg_new.params["grid_gate_v_s_V"] = 0.1;
            Device d_new(cfg_new);
            auto r_new = d_new.evaluate({{0, 2, 300}, 1050.0});

            auto cfg_ref = make_triode();
            cfg_ref.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                               "thermionic_emission", "space_charge_l0"};
            cfg_ref.params["grid_gate_v_s_V"] = 0.1;
            Device d_ref(cfg_ref);
            auto r_ref2 = d_ref.evaluate({{0, 2, 300}, 1050.0});
            const double I_k = r_ref2.diagnostics.at("I_k_unassigned");

            CHECK(I_k > 0.0);
            const double f_geo = 2.0 * 2.0e-5 / 2.0e-4;  
            const double share = r_new.diagnostics.at("I_g_electron") / I_k;
            CHECK(std::fabs(share - f_geo) <= 0.01);
            CHECK(std::fabs(r_new.i[0] + r_new.i[1] + r_new.i[2]) < 1e-15);
            CHECK_NEAR(r_new.i[2] + r_new.diagnostics.at("I_g_electron"), I_k, 1e-12);
        }
        
        {
            auto cfg = make_triode();
            cfg.modules.push_back("grid_interception");
            cfg.params["f_geo"] = 0.0;
            cfg.params["gas_ion_coefficient"] = 0.0;
            cfg.params["grid_leak_S"] = 1e-9;
            Device d(cfg);
            auto r = d.evaluate({{0, -5, 0}, 1050.0});
            CHECK_NEAR(r.diagnostics.at("I_g_leak"), -5e-9, 1e-15);
            CHECK(std::fabs(r.i[0] + r.i[1] + r.i[2]) < 1e-15);
        }
    }

    



{
    Material ox; ox.name = "oxide_cathode_ba_sr";
    ox.work_function_eV = 1.31;
    ox.richardson_lambda = 3.99e-4;

    DeviceConfig cfg;
    cfg.name = "ecc83_parity";
    cfg.cathode_temperature_K = 1050.0;
    cfg.geometry.cathode_area_m2 = 2.42e-5;
    cfg.geometry.d_cathode_grid_m = 2.36e-4;
    cfg.geometry.d_grid_anode_m = 2.2155e-3;
    cfg.geometry.grid.pitch_m = 1.954e-4;
    cfg.geometry.grid.wire_radius_m = 1.5e-5;
    cfg.electrodes = {
        {"K", Role::Cathode, ox},
        {"G", Role::Grid, {}},
        {"A", Role::Anode, {}},
    };
    cfg.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                   "thermionic_emission", "space_charge_l0", "grid_interception"};
    cfg.params["contact_potential_V"] = 0.60486;
    Device d(cfg);

    const double tol = 0.005;  
    const double n_sat = 4.0;
    auto reconstruct_Ik = [&](double icl, double isat) -> double {
        if (icl <= 0.0 || isat <= 0.0) return icl;
        double r = icl / isat;
        return icl * std::pow(1.0 + std::pow(r, n_sat), -1.0 / n_sat);
    };

    
    
    const std::vector<std::tuple<double, double, double, double, double,
                                 double, double, double, double, double>> parity_pts = {
        {-5.0,   460.0, 97.7073366520,  0.3127971495,  0.3257071941,
         1.8850561696e-04, 6.6970172448e-03, 1.8850558738e-04,
         1.8850558738e-04, 2.3641249740e-24},
        {-4.5,   370.0, 97.7073366520, -0.1083209885,  0.0504467514,
         1.1490345162e-05, 6.5955421928e-03, 1.1490345161e-05,
         1.1490345161e-05, 2.1387089541e-23},
        {-4.5,   440.0, 97.7073366520,  0.6081042299,  0.6096330531,
         4.8270970112e-04, 6.7374571542e-03, 4.8270652147e-04,
         4.8270652147e-04, 8.9846627337e-22},
        {-4.0,   330.0, 97.7073366520, -0.0177068276,  0.0855111564,
         2.5358142494e-05, 6.5955421928e-03, 2.5358142492e-05,
         2.5358142492e-05, 7.0050051731e-21},
        {-4.0,   420.0, 97.7073366520,  0.9034113104,  0.9035857260,
         8.7103841979e-04, 6.7689216548e-03, 8.7097871981e-04,
         8.7097871981e-04, 2.4060163081e-19},
        {-3.5,   290.0, 97.7073366520,  0.0729073334,  0.1353674502,
         5.0507356853e-05, 6.6443394552e-03, 5.0507356810e-05,
         5.0507356810e-05, 2.0707042423e-18},
        {-3.5,   400.0, 97.7073366520,  1.1987183908,  1.1987382012,
         1.3309746597e-03, 6.7956542934e-03, 1.3304854842e-03,
         1.3304854842e-03, 5.4547339445e-17},
        {-3.0,   240.0, 97.7073366520,  0.0611750345,  0.1280814559,
         4.6484980397e-05, 6.6402272553e-03, 4.6484980369e-05,
         4.6484980369e-05, 2.8284499183e-16},
        {-3.0,   370.0, 97.7073366520,  1.3916790115,  1.3916837920,
         1.6649228843e-03, 6.8114109598e-03, 1.6634403837e-03,
         1.6634403837e-03, 1.0121458114e-14},
        {-2.5,   200.0, 97.7073366520,  0.1517891954,  0.1901686619,
         8.4099167093e-05, 6.6660667336e-03, 8.4099166560e-05,
         8.4099166484e-05, 7.5945131830e-14},
        {-2.5,   340.0, 97.7073366520,  1.5846396322,  1.5846407857,
         2.0229237499e-03, 6.8261410865e-03, 2.0190417992e-03,
         2.0190417973e-03, 1.8232807991e-12},
        {-2.0,   150.0, 97.7073366520,  0.1400568966,  0.1814216850,
         7.8364084314e-05, 6.6632721618e-03, 7.8364083939e-05,
         7.8364073437e-05, 1.0502612507e-11},
        {-2.0,   310.0, 97.7073366520,  1.7776002529,  1.7776005313,
         2.4034468679e-03, 6.8400275835e-03, 2.3943734534e-03,
         2.3943731325e-03, 3.2090181261e-10},
        {-1.5,   100.0, 97.7073366520,  0.1283245977,  0.1728711272,
         7.2889834563e-05, 6.6603591250e-03, 7.2889834301e-05,
         7.2888384649e-05, 1.4496520410e-09},
        {-1.5,   280.0, 97.7073366520,  1.9705608736,  1.9705609408,
         2.8052274118e-03, 6.8532047534e-03, 2.7858775696e-03,
         2.7858221634e-03, 5.5406259919e-08},
        {-1.0,    60.0, 97.7073366520,  0.2189387586,  0.2436006123,
         1.2192726500e-04, 6.6803325140e-03, 1.2192726162e-04,
         1.2157411500e-04, 3.5314662014e-07},
        {-1.0,   250.0, 97.7073366520,  2.1635214943,  2.1635215105,
         3.2271941595e-03, 6.8657746553e-03, 3.1889704981e-03,
         3.1797340555e-03, 9.2364425988e-06},
        {-0.5,   10.0, 97.7073366520,  0.2072064598,  0.2338893030,
         1.1470934720e-04, 6.6780150611e-03, 1.1470934471e-04,
         1.0166794943e-04, 1.3041395279e-05},
        {-0.5,   210.0, 97.7073366520,  2.2541356552,  2.2541356635,
         3.4320479274e-03, 6.8714912304e-03, 3.3806371750e-03,
         2.9962898857e-03, 3.8434728930e-04},
        { 0.0,   10.0, 97.7073366520,  0.7072064598,  0.7079452308,
         6.0406372900e-04, 6.7487130312e-03, 6.0405403612e-04,
         5.1153134558e-04, 9.2522690544e-05},
    };

    for (size_t pi = 0; pi < parity_pts.size(); ++pi) {
        auto& pt = parity_pts[pi];
        double vg = std::get<0>(pt);
        double va = std::get<1>(pt);
        double exp_mu    = std::get<2>(pt);
        double exp_veff  = std::get<3>(pt);
        double exp_veff_s= std::get<4>(pt);
        double exp_icl   = std::get<5>(pt);
        double exp_isat  = std::get<6>(pt);
        double exp_ik    = std::get<7>(pt);
        double exp_ian   = std::get<8>(pt);
        double exp_ige   = std::get<9>(pt);

        auto r = d.evaluate({{0, vg, va}, 1050.0});
        auto& diag = r.diagnostics;
        double ik = reconstruct_Ik(diag.at("I_cl"), diag.at("I_sat"));

        CHECK_NEAR(diag.at("mu"),    exp_mu,    tol);
        CHECK_NEAR(diag.at("V_eff"), exp_veff,  tol);
        CHECK_NEAR(diag.at("V_eff_s"), exp_veff_s, tol);
        CHECK_NEAR(diag.at("I_cl"),  exp_icl,   tol);
        CHECK_NEAR(diag.at("I_sat"), exp_isat,  tol);
        CHECK_NEAR(ik,               exp_ik,    tol);
        CHECK_NEAR(r.i[2],           exp_ian,   tol);
        CHECK_NEAR(diag.at("I_g_electron"), exp_ige, tol);
    }
}


    {
        auto jac_near = [&](const Jacobian& a, const Jacobian& b, const char* tag) {
            for (size_t i = 0; i < a.size(); ++i)
                for (size_t j = 0; j < a[i].size(); ++j) {
                    double tol = 1e-5 * std::max(std::fabs(a[i][j]), std::fabs(b[i][j])) + 1e-12;
                    if (std::fabs(a[i][j] - b[i][j]) > tol) {
                        std::printf("JAC MISMATCH [%s] i=%zu j=%zu analytic=%.6e fd=%.6e tol=%.6e\n",
                                    tag, i, j, a[i][j], b[i][j], tol);
                    }
                    CHECK(std::fabs(a[i][j] - b[i][j]) <= tol);
                }
        };

        auto check_cfg = [&](DeviceConfig cfg,
                             const std::vector<std::pair<double, double>>& pts,
                             double T = 1050.0, double Vc = 0.0) {
            cfg.cathode_temperature_K = T;
            if (Vc != 0.0) cfg.params["contact_potential_V"] = Vc;
            Device d(cfg);
            CHECK(d.jacobian_method() == "analytic");
            const int ik = d.electrode_index(Role::Cathode);
            for (const auto& pt : pts) {
                OperatingPoint op{{0.0, pt.first, pt.second}, T};
                auto Ja = d.jacobian_analytic(op);
                auto Jf = d.jacobian_fd(op, 1e-4);
                jac_near(Ja, Jf, "check");
                if (ik >= 0) {
                    for (size_t j = 0; j < 3; ++j) {
                        double s = 0.0;
                        for (size_t i = 0; i < 3; ++i)
                            if (static_cast<int>(i) != ik) s += Ja[i][j];
                        CHECK(std::fabs(Ja[static_cast<size_t>(ik)][j] + s) < 1e-9);
                    }
                    for (size_t i = 0; i < 3; ++i)
                        CHECK(std::fabs(Ja[i][static_cast<size_t>(ik)]) < 1e-15);
                }
            }
        };

        
        
        const std::vector<std::pair<double, double>> pts = {
            {-5.0, 0.0}, {-1.0, 0.0}, {-0.2, 0.0}, {0.0, 1.0}, {0.2, 0.0},
            {1.0, 0.0}, {0.0, 50.0}, {0.0, 200.0}, {-1.0, 100.0}, {0.0, 1000.0},
            {10.0, 500.0}, {-2.0, 300.0}, {2.0, 200.0}, {0.0, 400.0}, {0.0, 600.0},
            {-10.0, 1000.0}, {-0.5, 0.0}, {0.5, 0.0}, {-1.0, 50.0}, {3.0, 150.0}
        };

        
        {
            auto cfg = make_triode();
            check_cfg(cfg, pts);
        }
        
        
        
        {
            auto cfg = make_triode();
            cfg.modules = {"electrostatics_l0", "schottky", "thermionic_emission", "space_charge_l0"};
            cfg.params["contact_potential_V"] = 0.5;
            std::vector<std::pair<double, double>> pts2;
            for (const auto& p : pts)
                if (!(p.first == -0.5 && p.second == 0.0)) pts2.push_back(p);
            check_cfg(cfg, pts2, 1050.0, 0.5);
        }
        
        {
            auto cfg = make_triode();
            cfg.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                           "thermionic_emission", "space_charge_l0"};
            check_cfg(cfg, pts);
        }
        
        
        {
            auto cfg = make_triode();
            cfg.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                           "thermionic_emission", "space_charge_l0", "grid_interception"};
            cfg.params["f_geo"] = 0.0;
            cfg.params["gas_ion_coefficient"] = 0.0;
            cfg.params["grid_leak_S"] = 0.0;
            check_cfg(cfg, pts);
        }
        
        
        {
            auto cfg = make_triode();
            cfg.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                           "thermionic_emission", "space_charge_l0", "grid_interception"};
            cfg.params["f_geo"] = 0.2;
            cfg.params["gas_ion_coefficient"] = 0.05;
            cfg.params["grid_leak_S"] = 1e-9;
            check_cfg(cfg, pts);
        }
        
        
        {
            auto cfg = make_triode();
            cfg.modules = {"electrostatics_l0", "schottky", "initial_velocity",
                           "thermionic_emission", "space_charge_l0", "grid_interception"};
            cfg.params["mu"] = 1.0;
            cfg.params["contact_potential_V"] = 0.3;
            cfg.params["gas_ion_coefficient"] = 0.05;
            cfg.params["grid_leak_S"] = 1e-9;
            const std::vector<std::pair<double, double>> sat_pts = {
                {0.0, 200.0}, {0.0, 500.0}, {-0.4, 0.0}, {0.1, 0.0}
            };
            check_cfg(cfg, sat_pts, 1050.0, 0.3);
        }
        
        {
            auto cfg = make_triode();
            Device d(cfg);
            OperatingPoint op{{0, -1, 250}, 0.0};
            auto Ja = d.jacobian_analytic(op);
            auto Jf = d.jacobian_fd(op, 1e-4);
            jac_near(Ja, Jf, "standalone");
            CHECK(d.jacobian_method() == "analytic");
        }

        
        {
            auto cfg = make_triode();
            Device d(cfg);
            OperatingPoint op{{0, -1, 250}, 0.0};
            const int rep = 2000;
            auto t0 = std::clock();
            for (int k = 0; k < rep; ++k) d.jacobian_analytic(op);
            auto t1 = std::clock();
            for (int k = 0; k < rep; ++k) d.jacobian_fd(op, 1e-4);
            auto t2 = std::clock();
            double ta = (double)(t1 - t0) / CLOCKS_PER_SEC;
            double tf = (double)(t2 - t1) / CLOCKS_PER_SEC;
            std::printf("B6 timing: analytic=%.4fs  fd=%.4fs  ratio(fd/analytic)=%.2f\n",
                        ta, tf, (ta > 0.0) ? tf / ta : -1.0);
        }
    }

    
    {
        
        auto cfg = make_triode();
        cfg.modules.push_back("capacitance");
        Device d(cfg);
        auto r = d.evaluate({{0, -1, 250}, 0.0});

        
        for (size_t i = 0; i < r.c.size(); ++i)
            for (size_t j = 0; j < r.c[i].size(); ++j)
                CHECK(std::fabs(r.c[i][j] - r.c[j][i]) < 1e-18);

        
        for (size_t i = 0; i < r.c.size(); ++i)
            CHECK(r.c[i][i] > 0.0);

        
        for (size_t i = 0; i < r.c.size(); ++i) {
            double s = 0.0;
            for (size_t j = 0; j < r.c[i].size(); ++j) s += r.c[i][j];
            CHECK(std::fabs(s) < 1e-15);
        }

        
        auto cfg2 = cfg;
        cfg2.geometry.cathode_area_m2 *= 2.0;
        Device d2(cfg2);
        auto r2 = d2.evaluate({{0, -1, 250}, 0.0});
        for (size_t i = 0; i < r.c.size(); ++i)
            for (size_t j = 0; j < r.c[i].size(); ++j)
                CHECK_NEAR(r2.c[i][j], 2.0 * r.c[i][j], 1e-15);

        
        auto cfg3 = cfg;
        cfg3.geometry.d_cathode_grid_m *= 2.0;
        Device d3(cfg3);
        auto r3 = d3.evaluate({{0, -1, 250}, 0.0});
        CHECK_NEAR(std::fabs(r3.c[0][1]), std::fabs(r.c[0][1]) / 2.0, 0.01);

        
        {
            const double C_gk = std::fabs(r.c[0][1]);
            const double C_ak = std::fabs(r.c[0][2]);
            const double expect = cfg.geometry.d_cathode_grid_m /
                                  (cfg.geometry.d_cathode_grid_m + cfg.geometry.d_grid_anode_m);
            CHECK_NEAR(C_ak / C_gk, expect, 1e-12);
        }

        
        CHECK(d.jacobian_method() == "analytic");
        auto op = d.make_op({{"G", -1.0}, {"A", 250.0}});
        auto Ja = d.jacobian_analytic(op);
        auto Jf = d.jacobian_fd(op, 1e-4);
        for (size_t i = 0; i < Ja.size(); ++i)
            for (size_t j = 0; j < Ja[i].size(); ++j)
                CHECK_NEAR(Ja[i][j], Jf[i][j], 1e-5);

        
        auto cm = d.capacitance_matrix(op);
        CHECK(!cm.empty());
        CHECK(cm.size() == 3 && cm[0].size() == 3);
    }

    
    {
        auto cfg = make_triode();
        cfg.geometry.planes = {
            {"K", 0.0, {}},
            {"G", cfg.geometry.d_cathode_grid_m, cfg.geometry.grid},
            {"A", cfg.geometry.d_cathode_anode_m(), {}},
        };
        Device d(cfg);
        CHECK(d.config().geometry.planes.size() == 3);
    }

    
    {
        auto cfg = make_triode();
        cfg.cathode_temperature_K = 2000.0;
        cfg.modules = {"electrostatics_l0", "thermionic_emission", "poisson_1d"};
        Device d(cfg);
        auto r = d.evaluate({{0, 0, 100}, 2000.0});
        CHECK(r.diagnostics.at("I_cl") > 0.0);
        CHECK(r.diagnostics.at("I_k_unassigned") > 0.0);
        CHECK(std::isfinite(r.diagnostics.at("I_cl")));
        CHECK(std::isfinite(r.diagnostics.at("I_k_unassigned")));
        const double perveance =
            (4.0 / 9.0) * constants::eps0 *
            std::sqrt(2.0 * constants::q / constants::me) *
            cfg.geometry.cathode_area_m2 /
            std::pow(cfg.geometry.d_cathode_grid_m +
                     cfg.geometry.d_grid_anode_m, 2);
        const double expected = perveance *
            std::pow(std::max(0.0, r.diagnostics.at("V_eff")), 1.5);
        CHECK(std::abs(r.diagnostics.at("I_cl") - expected) / expected < 1e-2);
        CHECK_NEAR(r.diagnostics.at("I_k_unassigned"),
                   r.diagnostics.at("I_cl"), 1e-2);
        const auto zero_voltage = d.evaluate({{0, 0, 0}, 2000.0});
        CHECK(zero_voltage.diagnostics.at("I_cl") == 0.0);
        CHECK(zero_voltage.diagnostics.at("I_k_unassigned") == 0.0);
    }

    
    
    {
        const auto solve = [](size_t nx, size_t ny, double sor_omega = 1.65) {
            auto cfg = make_triode();
            cfg.cathode_temperature_K = 2000.0;
            cfg.modules = {"electrostatics_l0", "thermionic_emission",
                           "space_charge_2d", "grid_interception"};
            cfg.params["poisson_nx"] = static_cast<double>(nx);
            cfg.params["poisson_ny"] = static_cast<double>(ny);
            cfg.params["poisson_sor_omega"] = sor_omega;
            Device device(cfg);
            try {
                return device.evaluate({{0, 0, 100}, 2000.0});
            } catch (const std::exception& e) {
                throw std::runtime_error(
                    std::to_string(nx) + "x" + std::to_string(ny) + ": " +
                    e.what());
            }
        };

        try {
            const auto coarse = solve(21, 11);
            const auto default_grid = solve(41, 21);
            const auto fine_grid = solve(81, 41, 0.0);
            const auto current = [](const Result& result) {
                return -result.i[0];
            };
            const auto intercept = [](const Result& result) {
                return result.diagnostics.at(
                    "poisson_2d_grid_intercept_fraction");
            };
            for (const Result* result : {&coarse, &default_grid, &fine_grid}) {
                CHECK(std::isfinite(current(*result)));
                CHECK(current(*result) >= 0.0);
                CHECK(std::isfinite(result->diagnostics.at(
                    "poisson_2d_cathode_field_V_m")));
                CHECK(intercept(*result) >= 0.0 && intercept(*result) <= 1.0);
            }
            CHECK(coarse.diagnostics.at("poisson_2d_converged") == 0.0);
            CHECK(std::abs(coarse.diagnostics.at(
                      "poisson_2d_cathode_field_V_m")) >= 1e-2);
            CHECK(default_grid.diagnostics.at("poisson_2d_converged") == 1.0);
            CHECK(std::abs(default_grid.diagnostics.at(
                      "poisson_2d_cathode_field_V_m")) < 1e-2);
            CHECK(fine_grid.diagnostics.at("poisson_2d_converged") == 1.0);
            CHECK(std::abs(fine_grid.diagnostics.at(
                      "poisson_2d_cathode_field_V_m")) < 1e-2);
            CHECK_NEAR(default_grid.diagnostics.at("I_g_electron"),
                       default_grid.i[1], 1e-12);
            CHECK_NEAR(default_grid.i[1] + default_grid.i[2],
                       -default_grid.i[0], 1e-12);
            CHECK(default_grid.i[1] > 0.0);
            CHECK(default_grid.i[2] > 0.0);
            CHECK(default_grid.diagnostics.at("poisson_2d_iterations") <= 96.0);
            CHECK(default_grid.diagnostics.at(
                      "poisson_2d_hot_capacitance_converged") == 1.0);
            CHECK(default_grid.c.size() == 3);
            if (default_grid.c.size() == 3) {
                for (size_t i = 0; i < 3; ++i) {
                    CHECK(default_grid.c[i].size() == 3);
                    CHECK(default_grid.c[i][i] > 0.0);
                    double row_sum = 0.0;
                    for (size_t j = 0; j < 3; ++j) {
                        CHECK(std::isfinite(default_grid.c[i][j]));
                        CHECK(std::abs(default_grid.c[i][j] -
                                       default_grid.c[j][i]) < 1e-15);
                        row_sum += default_grid.c[i][j];
                    }
                    CHECK(std::abs(row_sum) <
                          1e-12 * std::max({1.0, std::abs(row_sum)}));
                }
            }
        } catch (const std::exception& e) {
            std::printf("space_charge_2d convergence test exception: %s\n",
                        e.what());
            ++failures;
        }
        auto cfg = make_triode();
        cfg.cathode_temperature_K = 2000.0;
        cfg.modules = {"electrostatics_l0", "thermionic_emission",
                       "space_charge_2d", "grid_interception"};
        cfg.params["poisson_nx"] = 13.0;
        cfg.params["poisson_ny"] = 7.0;
        cfg.params["poisson_current_iterations"] = 3.0;
        cfg.params["poisson_field_tolerance_V_m"] = 1e-12;
        Device limited(cfg);
        try {
            auto limited_result = limited.evaluate({{0, 0, 100}, 2000.0});
            CHECK(limited_result.diagnostics.at("poisson_2d_converged") == 0.0);
        } catch (const std::exception& e) {
            std::printf("limited space_charge_2d exception: %s\n", e.what());
            ++failures;
        }
    }

    
    
    {
        const auto solve_mu = [](size_t nx, size_t ny, double wire_radius_m) {
            auto cfg = make_triode();
            cfg.geometry.grid.wire_radius_m = wire_radius_m;
            cfg.modules = {"poisson_2d", "thermionic_emission", "space_charge_l0"};
            cfg.params["poisson_nx"] = static_cast<double>(nx);
            cfg.params["poisson_ny"] = static_cast<double>(ny);
            Device device(cfg);
            const auto result = device.evaluate({{0, -1, 250}, 1050.0});
            CHECK(std::isfinite(result.diagnostics.at("mu")));
            CHECK(result.diagnostics.at("mu") > 0.0);
            CHECK(std::isfinite(result.diagnostics.at("V_eff")));
            CHECK(std::isfinite(result.diagnostics.at("E_k_laplace")));
            CHECK(result.i[2] >= 0.0);
            CHECK(result.c.size() == 3);
            if (result.c.size() == 3) {
                for (size_t i = 0; i < 3; ++i) {
                    CHECK(result.c[i].size() == 3);
                    CHECK(result.c[i][i] > 0.0);
                    for (size_t j = 0; j < 3; ++j)
                        CHECK_NEAR(result.c[i][j], result.c[j][i], 1e-10);
                }
            }
            return result.diagnostics.at("mu");
        };
        const double wire_radius_m = 2e-5;
        const double mu_41 = solve_mu(41, 21, wire_radius_m);
        const double mu_81 = solve_mu(81, 41, wire_radius_m);
        const double mu_161 = solve_mu(161, 81, wire_radius_m);
        CHECK(std::abs(mu_81 - mu_161) < std::abs(mu_41 - mu_81));

        auto unsupported_geometry = make_triode();
        unsupported_geometry.geometry.type = GeometryType::Cylindrical;
        unsupported_geometry.modules = {"poisson_2d"};
        bool rejected = false;
        try {
            Device invalid(unsupported_geometry);
        } catch (const std::domain_error&) {
            rejected = true;
        }
        CHECK(rejected);
    }

    
    {
        auto cfg = make_triode();
        cfg.electrodes.insert(cfg.electrodes.begin() + 2,
                              {"S", Role::Screen, {}});
        cfg.electrodes.insert(cfg.electrodes.begin() + 3,
                              {"SP", Role::Suppressor, {}});
        cfg.modules = {"electrostatics_planes", "field_emission"};
        cfg.params["mu"] = 20.0;
        cfg.params["mu_screen"] = 50.0;
        cfg.params["mu_suppressor"] = 40.0;
        cfg.params["field_emission_alpha"] = 1e-12;
        cfg.params["field_emission_beta"] = 6e9;
        Device d(cfg);
        OperatingPoint op = d.make_op({
            {"G", -1.0},
            {"S", 100.0},
            {"SP", 5.0},
            {"A", 250.0},
        });
        auto r = d.evaluate(op);
        CHECK_NEAR(r.diagnostics.at("V_screen_eff"),
                   100.0 + 250.0 / 50.0, 1e-12);
        CHECK_NEAR(r.diagnostics.at("V_suppressor_eff"),
                   5.0 + 250.0 / 40.0, 1e-12);
        CHECK(r.diagnostics.at("J_field_A_m2") >= 0.0);
        CHECK(r.diagnostics.at("I_field_A") >= 0.0);
    }

    
    {
        auto cfg = make_triode();
        cfg.electrodes.insert(cfg.electrodes.begin() + 2,
                              {"S", Role::Screen, {}});
        cfg.electrodes.insert(cfg.electrodes.begin() + 3,
                              {"SP", Role::Suppressor, {}});
        cfg.modules = {"electrostatics_planes", "thermionic_emission",
                       "space_charge_l0", "multigrid_distribution"};
        cfg.params["mu"] = 20.0;
        cfg.params["grid_intercept_fraction"] = 0.1;
        cfg.params["screen_intercept_fraction"] = 0.2;
        cfg.params["suppressor_intercept_fraction"] = 0.05;
        cfg.params["multigrid_gate_V"] = 0.1;
        Device d(cfg);
        OperatingPoint op = d.make_op({
            {"G", 1.0},
            {"S", 100.0},
            {"SP", 5.0},
            {"A", 250.0},
        });
        auto r = d.evaluate(op);
        const double primary = r.diagnostics.at("I_k_unassigned");
        
        CHECK(r.diagnostics.at("I_k_unassigned") == 0.0);
        CHECK(r.diagnostics.at("I_grid_electron") >= 0.0);
        CHECK(r.diagnostics.at("I_screen_electron") >= 0.0);
        CHECK(r.diagnostics.at("I_suppressor_electron") >= 0.0);
        CHECK(r.diagnostics.at("I_anode_electron") >= 0.0);
        CHECK(std::fabs(r.i[0] + r.i[1] + r.i[2] + r.i[3] + r.i[4]) < 1e-15);
        CHECK_NEAR(r.diagnostics.at("I_grid_electron") +
                       r.diagnostics.at("I_screen_electron") +
                       r.diagnostics.at("I_suppressor_electron") +
                       r.diagnostics.at("I_anode_electron"),
                   -r.i[0], 1e-12);
        CHECK(primary >= 0.0);

        auto invalid_cfg = cfg;
        invalid_cfg.params["grid_intercept_fraction"] = 0.8;
        try {
            Device invalid(invalid_cfg);
            CHECK(false);
        } catch (const std::invalid_argument& e) {
            CHECK(std::string(e.what()).find("sum to at most 1") != std::string::npos);
        }
    }

    
    {
        auto cfg = make_triode();
        cfg.modules = {"electrostatics_l0", "degradation",
                       "thermionic_emission", "space_charge_l0",
                       "noise", "transit_time"};
        cfg.params["noise_gamma2"] = 1.0;
        cfg.params["flicker_coefficient"] = 2.0e-6;
        cfg.params["flicker_alpha"] = 1.0;
        cfg.params["flicker_frequency_Hz"] = 4.0;
        cfg.params["degradation_delta_work_eV"] = 0.1;
        cfg.params["degradation_tau_s"] = 100.0;
        cfg.params["work_function_initial_eV"] = 1.5;
        Device d(cfg);
        OperatingPoint op = d.make_op({{"G", -1.0}, {"A", 250.0}});
        op.age_s = 100.0;
        auto r = d.evaluate(op);
        op.age_s = 0.0;
        const auto unaged = d.evaluate(op);

        const double ia = r.i[2];
        const double shot = r.diagnostics.at("S_i_shot_A2_Hz");
        CHECK_NEAR(shot, 2.0 * constants::q * ia, 1e-15);
        CHECK_NEAR(r.diagnostics.at("S_i_flicker_A2_Hz"),
                   2.0e-6 * ia / 4.0, 1e-15);
        CHECK(r.diagnostics.at("transit_time_s") >= 0.0);
        CHECK(r.diagnostics.at("electron_velocity_m_s") > 0.0);
        const double expected_velocity =
            std::sqrt(2.0 * constants::q * 250.0 / constants::me);
        CHECK_NEAR(r.diagnostics.at("electron_velocity_m_s"),
                   expected_velocity, 1e-12);
        CHECK_NEAR(r.diagnostics.at("transit_time_s"),
                   3.0 * cfg.geometry.d_cathode_anode_m() / expected_velocity,
                   1e-12);
        CHECK(r.diagnostics.at("work_function_delta_eV") > 0.0);
        CHECK(r.diagnostics.at("I_sat") < unaged.diagnostics.at("I_sat"));
        CHECK_NEAR(r.diagnostics.at("work_function_effective_eV"),
                   1.5 + 0.1 * (1.0 - std::exp(-1.0)), 1e-12);
        auto invalid_cfg = cfg;
        invalid_cfg.params.erase("degradation_tau_s");
        try {
            Device invalid(invalid_cfg);
            CHECK(false);
        } catch (const std::invalid_argument& e) {
            CHECK(std::string(e.what()).find("degradation_tau_s") != std::string::npos);
        }

        auto invalid_noise_cfg = cfg;
        invalid_noise_cfg.params["noise_gamma2"] = -1.0;
        try {
            Device invalid(invalid_noise_cfg);
            CHECK(false);
        } catch (const std::invalid_argument& e) {
            CHECK(std::string(e.what()).find("noise_gamma2") != std::string::npos);
        }
    }

    
    {
        auto cfg = make_triode();
        cfg.modules = {"secondary_emission"};
        try {
            Device invalid(cfg);
            CHECK(false);
        } catch (const std::invalid_argument& e) {
            CHECK(std::string(e.what()).find(
                      "secondary_emission is unavailable") != std::string::npos);
        }
    }

    
    {
        
        {
            auto cfg = make_triode();
            cfg.modules.push_back("thermal");
            cfg.params["cathode_emissivity"] = 0.3;
            cfg.params["cathode_radiating_area_m2"] = 2.42e-5;
            Device d(cfg);
            auto r = d.evaluate({{0, -1, 250}, 0.0});
            CHECK_NEAR(r.diagnostics.at("T_k"), 1050.0, 1e-12);
            CHECK_NEAR(r.diagnostics.at("P_rad_W"), 0.0, 1e-15);
            CHECK_NEAR(r.diagnostics.at("P_cool_W"), 0.0, 1e-15);
        }
    }

    if (failures == 0) std::puts("all tests passed");
    return failures == 0 ? 0 : 1;
}
