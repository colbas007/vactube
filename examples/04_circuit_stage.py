"""Пример C2: каскад с общим катодом — рабочая точка и малосигнальный анализ.

Запуск:
    python examples/04_circuit_stage.py
"""

from vactube import load_tube
from vactube import _core as c
from vactube import circuits


def main():
    cfg = load_tube("configs/tubes/ecc83_mullard.yaml")
    dev = c.Device(cfg)

    
    result, J = circuits.operating_point_common_cathode(
        dev, Vb=250.0, Ra=100e3, Rk=1.5e3, Vg_dc=0.0, T=1050.0
    )

    gm, rp, mu = circuits.small_signal(dev, result.op)
    Av_nb = circuits.voltage_gain_no_cathode_bypass(mu, rp, 100e3, 1.5e3)
    Av_cb = circuits.voltage_gain_cathode_bypass(mu, rp, 100e3)

    print(f"Tube: {cfg.name}")
    print(f"  Converged: {result.converged} (iterations = {result.iterations})")
    print(f"  Ia = {result.ia:.6f} A")
    print(f"  Vgk = {result.vgk:+.4f} V, Vak = {result.vak:+.4f} V, Vk = {result.vk:+.4f} V")
    print(f"  gm = {gm:.6f} S, rp = {rp:.2f} Ohm, mu = {mu:.2f}")
    print(f"  Av (no cathode bypass) = {Av_nb:.2f}")
    print(f"  Av (cathode bypass)    = {Av_cb:.2f}")


if __name__ == "__main__":
    main()
