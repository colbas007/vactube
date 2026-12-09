"""Пользовательская лампа без YAML: геометрия, материалы и модули задаются в коде."""
import vactube as vt

cfg = vt.DeviceConfig()
cfg.name = "my_tube"

cfg.geometry.cathode_area_m2 = 2e-4
cfg.geometry.d_cathode_grid_m = 4e-4
cfg.geometry.d_grid_anode_m = 2e-3
cfg.geometry.grid.pitch_m = 3e-4
cfg.geometry.grid.wire_radius_m = 3e-5

ox = vt.Material(); ox.work_function_eV = 1.6
k, g, a = vt.Electrode(), vt.Electrode(), vt.Electrode()
k.name, k.role, k.material = "K", vt.Role.Cathode, ox
g.name, g.role = "G", vt.Role.Grid
a.name, a.role = "A", vt.Role.Anode
cfg.electrodes = [k, g, a]
cfg.modules = ["electrostatics_l0", "schottky", "initial_velocity", "thermionic_emission", "space_charge_l0"]

dev = vt.Device(cfg)
op = dev.op(G=-2, A=200)          
r = dev.evaluate(op)
print("Ia =", r["A"], "A;  mu =", r.diagnostics["mu"])
