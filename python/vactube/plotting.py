"""Анодные характеристики (поиск электродов по ролям, а не по именам)."""
import numpy as np

from . import _core as c


def _first_role(device: "c.Device", role: "c.Role", name: str) -> int:
    idx = device.electrode_index(role)
    if idx < 0:
        raise ValueError(f"device has no electrode with role {name!r}")
    return idx


def anode_curves(device: "c.Device", va, vg_list, temperature_K=0.0):
    """Возвращает {vg: массив Ia(Va)}. Сетка и анод ищутся по ролям Grid/Anode."""
    ig = _first_role(device, c.Role.Grid, "Grid")
    ia = _first_role(device, c.Role.Anode, "Anode")
    out = {}
    for vg in vg_list:
        ys = []
        for v in va:
            op = device.op()  
            volts = list(op.v)
            volts[ig] = float(vg)
            volts[ia] = float(v)
            op.v = volts
            op.cathode_temperature_K = temperature_K
            ys.append(device.evaluate(op).i[ia])
        out[vg] = np.array(ys)
    return out


def plot_anode_curves(curves, va, ax=None):
    import matplotlib.pyplot as plt
    ax = ax or plt.gca()
    for vg, ia in curves.items():
        ax.plot(va, np.asarray(ia) * 1e3, label=f"Vg = {vg:g} V")
    ax.set_xlabel("Va, V"); ax.set_ylabel("Ia, mA"); ax.legend(); ax.grid(True)
    return ax
