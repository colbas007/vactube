"""Каскад с общим катодом: решение рабочей точки и малосигнальные параметры."""

import vactube as vt
from vactube import circuits


cfg = vt.load_tube("configs/tubes/ecc83_mullard.yaml")
dev = vt.Device(cfg)

result, _ = circuits.operating_point_common_cathode(
    dev,
    Vb=250.0,
    Ra=100e3,
    Rk=1.5e3,
    Vg_dc=0.0,
    T=1050.0,
)
gm, rp, mu = circuits.small_signal(dev, result.op)

print("Ia =", f"{result.ia:.6e}", "A")
print("Vgk =", f"{result.vgk:+.3f}", "V")
print("Vak =", f"{result.vak:+.3f}", "V")
print("gm =", f"{gm:.6e}", "S")
print("rp =", f"{rp:.3e}", "Ohm")
print("mu =", f"{mu:.3f}")
