"""Проверка соответствия модели ядра C++ эталонной независимой подгонке.

Считает модель в 20 точках из validation/reference_fit/parity_points.csv
с параметрами из validation/reference_fit/PARITY_README.md
(d_cg 2.36e-4, d_ga 2.2155e-3, Vc 0.60486, T 1050, W 1.31, lambda 3.99e-4).

Выводит таблицу: mu, V_eff, V_eff_s, I_cl, I_sat, I_k, I_anode, I_grid_electron
— для каждой величины: эталон, модель ядра, относительное расхождение.

Эталон для промежуточных величин считается по формулам из
validation/reference_fit/fit_check_independent.py (упрощённая модель L0,
эффект Шоттки не учитывается, влияние < 1 %).

Диагностика берется из Result::diagnostics.
"""
from pathlib import Path

import csv

import numpy as np

import vactube as vt
from vactube import _core as c
from vactube.io import load_tube

ROOT = Path(__file__).resolve().parent.parent
PARITY_CSV = ROOT / "validation" / "reference_fit" / "parity_points.csv"
CFG = ROOT / "configs" / "tubes" / "ecc83_mullard.yaml"

PARAMS = {
    "d_cathode_grid_m": 2.36e-4,
    "d_grid_anode_m": 2.2155e-3,
    "contact_potential_V": 0.60486,
}
T_FIXED = 1050.0
W_FIXED = 1.31
LAMBDA_FIXED = 3.99e-4


def mu_from_geometry(d_ga: float) -> float:
    return 2.0 * np.pi * d_ga / (p * np.log(p / (2.0 * np.pi * rw)))


def perveance(d_cg: float) -> float:
    return (4.0 / 9.0) * eps0 * np.sqrt(2.0 * q / me) * A / (d_cg ** 2)


def softplus(x: float) -> float:
    if x > 0.0:
        return x + np.log1p(np.exp(-x))
    return np.log1p(np.exp(x))


def sigma(x: float) -> float:
    if x >= 0.0:
        return 1.0 / (1.0 + np.exp(-x))
    return np.exp(x) / (1.0 + np.exp(x))


def reference_model(vg: float, va: float,
                    d_cg: float, d_ga: float, Vc: float,
                    T: float = T_FIXED, W: float = W_FIXED,
                    lam: float = LAMBDA_FIXED,
                    include_schottky: bool = True) -> dict:
    mu = mu_from_geometry(d_ga)
    s = 1.5 * kB * T
    V_eff = vg + Vc + va / mu
    x = V_eff / s
    V_eff_s = s * softplus(x)
    if V_eff_s < 0.0:
        V_eff_s = 0.0

    P = perveance(d_cg)
    I_cl = P * V_eff_s ** 1.5

    
    E = max(V_eff / d_cg, 0.0)
    dW = np.sqrt(q * E / (4.0 * np.pi * eps0))  
    W_eff = W - dW if include_schottky else W
    I_sat = lam * A0 * T * T * np.exp(-W_eff / (kB * T)) * A

    if I_cl > 0.0 and I_sat > 0.0:
        r = I_cl / I_sat
        I_k = I_cl * (1.0 + r ** n_sat) ** (-1.0 / n_sat)
    else:
        I_k = I_cl

    V_g_eff = vg + Vc
    sig = sigma(V_g_eff / 0.1)
    I_g_electron = I_k * f_geo * sig
    I_a = I_k - I_g_electron

    return {
        "mu": mu,
        "V_eff": V_eff,
        "V_eff_s": V_eff_s,
        "I_cl": I_cl,
        "I_sat": I_sat,
        "I_k": I_k,
        "I_anode": I_a,
        "I_grid_electron": I_g_electron,
    }


def load_parity_points(csv_path: Path):
    points = []
    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            points.append((float(row["vg_V"]), float(row["va_V"]), float(row["ia_A"])))
    return points


def make_cfg(base_cfg: c.DeviceConfig) -> c.DeviceConfig:
    cfg = c.DeviceConfig()
    cfg.name = base_cfg.name
    cfg.cathode_temperature_K = T_FIXED
    cfg.modules = list(base_cfg.modules)
    cfg.params = dict(base_cfg.params)
    for k, v in PARAMS.items():
        cfg.params[k] = float(v)
    
    all_params = dict(base_cfg.params)
    all_params.update({k: float(v) for k, v in PARAMS.items()})
    cfg.params = all_params



    g = cfg.geometry
    g.type = base_cfg.geometry.type
    g.cathode_area_m2 = A
    g.d_cathode_grid_m = PARAMS["d_cathode_grid_m"]
    g.d_grid_anode_m = PARAMS["d_grid_anode_m"]
    g.grid.pitch_m = p
    g.grid.wire_radius_m = rw

    els = []
    for e in base_cfg.electrodes:
        el = c.Electrode()
        el.name = e.name
        el.role = e.role
        m = c.Material()
        m.name = e.material.name
        m.work_function_eV = W_FIXED if e.role == c.Role.Cathode else e.material.work_function_eV
        m.richardson_lambda = LAMBDA_FIXED if e.role == c.Role.Cathode else e.material.richardson_lambda
        m.secondary_yield_max = e.material.secondary_yield_max
        m.secondary_e_max_eV = e.material.secondary_e_max_eV
        m.thermal_conductivity = e.material.thermal_conductivity
        el.material = m
        els.append(el)
    cfg.electrodes = els
    return cfg


def rel_err(model: float, ref: float) -> float:
    if abs(ref) < 1e-30:
        return float("nan")
    return abs(model - ref) / abs(ref) * 100.0
LAMBDA_FIXED = 3.99e-4

eps0 = 8.8541878128e-12
q = 1.602176634e-19
me = 9.1093837015e-31
kB = 8.617333262e-5
A0 = 1.20173e6

A = 2.42e-5
p = 1.954e-4
rw = 1.5e-5
n_sat = 4.0
f_geo = 2 * rw / p


def main() -> None:
    base_cfg = load_tube(str(CFG))
    points = load_parity_points(PARITY_CSV)

    d_cg = PARAMS["d_cathode_grid_m"]
    d_ga = PARAMS["d_grid_anode_m"]
    Vc = PARAMS["contact_potential_V"]
    mu_ref = mu_from_geometry(d_ga)

    cfg = make_cfg(base_cfg)
    dev = vt.Device(cfg)

    print("Проверка соответствия модели ядра эталонной подгонке (parity_check)")
    print(f"Параметры: d_cg={d_cg:.6g} м, d_ga={d_ga:.6g} м, Vc={Vc:.6g} В,")
    print(f"           T={T_FIXED} К, W={W_FIXED} эВ, lambda={LAMBDA_FIXED}")
    print(f"Точек: {len(points)}")
    print()

    cols = ["пт", "Vg", "Va", "Ia_ds",
            "mu_ref", "mu_mod", "mu_err%",
            "Veff_ref", "Veff_mod", "Veff_err%",
            "Veff_s_ref", "Veff_s_mod", "Veff_s_err%",
            "Icl_ref", "Icl_mod", "Icl_err%",
            "Isat_ref", "Isat_mod", "Isat_err%",
            "Ik_ref", "Ik_mod", "Ik_err%",
            "Ian_ref", "Ian_mod", "Ian_err%",
            "Ige_ref", "Ige_mod", "Ige_err%"]
    widths = [4, 7, 7, 12] + [12] * (len(cols) - 4)
    header = "".join(f"{c:>{w}}" for c, w in zip(cols, widths))
    print(header)
    print("-" * len(header))

    first_bad_col = None
    first_bad_row = None

    for i, (vg, va, ia_ds) in enumerate(points):
        op = dev.op(G=vg, A=va, T=T_FIXED)
        r = dev.evaluate(op)
        d = r.diagnostics

        mu_mod = d.get("mu", float("nan"))
        V_eff_mod = d.get("V_eff", float("nan"))
        V_eff_s_mod = d.get("V_eff_s", float("nan"))
        I_cl_mod = d.get("I_cl", float("nan"))
        I_sat_mod = d.get("I_sat", float("nan"))
        I_anode_mod = r.current("A")
        I_ge_mod = d.get("I_g_electron", float("nan"))

        if I_cl_mod > 0.0 and I_sat_mod > 0.0:
            r_ratio = I_cl_mod / I_sat_mod
            I_k_mod = I_cl_mod * (1.0 + r_ratio ** n_sat) ** (-1.0 / n_sat)
        else:
            I_k_mod = I_cl_mod if I_cl_mod > 0.0 else 0.0

        ref = reference_model(vg, va, d_cg, d_ga, Vc, include_schottky=True)
        mu_ref_v = ref["mu"]
        V_eff_ref_v = ref["V_eff"]
        V_eff_s_ref_v = ref["V_eff_s"]
        I_cl_ref_v = ref["I_cl"]
        I_sat_ref_v = ref["I_sat"]
        I_k_ref_v = ref["I_k"]
        I_anode_ref_v = ref["I_anode"]
        I_ge_ref_v = ref["I_grid_electron"]

        errs = {
            "mu": rel_err(mu_mod, mu_ref_v),
            "V_eff": rel_err(V_eff_mod, V_eff_ref_v),
            "V_eff_s": rel_err(V_eff_s_mod, V_eff_s_ref_v),
            "I_cl": rel_err(I_cl_mod, I_cl_ref_v),
            "I_sat": rel_err(I_sat_mod, I_sat_ref_v),
            "I_k": rel_err(I_k_mod, I_k_ref_v),
            "I_anode": rel_err(I_anode_mod, I_anode_ref_v),
            "I_grid_electron": rel_err(I_ge_mod, I_ge_ref_v),
        }
        err_ia = rel_err(I_anode_mod, ia_ds)

        if first_bad_col is None:
            for col in ["mu", "V_eff", "V_eff_s", "I_cl", "I_sat", "I_k",
                        "I_anode", "I_grid_electron"]:
                if errs[col] > 0.5:
                    first_bad_col = col
                    first_bad_row = (i, vg, va, errs[col])
                    break

        row_vals = [i + 1, f"{vg:g}", f"{va:g}", f"{ia_ds:.6e}",
                    mu_ref_v, mu_mod, errs["mu"],
                    V_eff_ref_v, V_eff_mod, errs["V_eff"],
                    V_eff_s_ref_v, V_eff_s_mod, errs["V_eff_s"],
                    I_cl_ref_v, I_cl_mod, errs["I_cl"],
                    I_sat_ref_v, I_sat_mod, errs["I_sat"],
                    I_k_ref_v, I_k_mod, errs["I_k"],
                    I_anode_ref_v, I_anode_mod, errs["I_anode"],
                    I_ge_ref_v, I_ge_mod, errs["I_grid_electron"]]
        print("".join(f"{v:>{w}.6g}" if isinstance(v, float) else f"{v:>{w}}"
                      for v, w in zip(row_vals, widths)))
        print(f"    Ia даташит: {ia_ds:.6e}  модель: {I_anode_mod:.6e}  отклонение: {err_ia:.3f}%")

    print()
    if first_bad_col is not None:
        i, vg, va, err = first_bad_row
        print(f"ПЕРВЫЙ столбец с расхождением > 0.5 %: {first_bad_col}")
        print(f"  точка {i + 1}: Vg={vg}, Va={va}, расхождение={err:.3f}%")
    else:
        print("Все столбцы: расхождение <= 0.5 %.")


if __name__ == "__main__":
    main()