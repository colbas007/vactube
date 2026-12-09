"""Сравнение модели с двумя точками из даташита ECC83/12AX7.

Загружает datasheet_points.csv (vg, va, ia, gm, rp, mu), считает модель
в тех же точках через Device::evaluate + центральные разности для gm/rp,
печатает таблицу модели против даташита с относительными отклонениями.

Только сравнение. Подгонку (подбор параметров) не делать.
"""
from pathlib import Path

import csv

import vactube as vt
from vactube import _core as c

ROOT = Path(__file__).resolve().parent.parent
CSV = ROOT / "validation" / "reference_data" / "ecc83" / "datasheet_points.csv"
CFG = ROOT / "configs" / "tubes" / "ecc83_mullard.yaml"


H = 1.0e-3


def evaluate_point(dev: c.Device, vg: float, va: float, T: float) -> float:
    """Ток анода (А) в точке (Vg, Va) при температуре катода T."""
    op = dev.op(G=vg, A=va, T=T)
    r = dev.evaluate(op)
    return r.current("A")


def gm_rp(dev: c.Device, vg: float, va: float, T: float):
    """gm = dIa/dVg, rp = dVa/dIa по центральным разностям."""
    ia_plus = evaluate_point(dev, vg + H, va, T)
    ia_minus = evaluate_point(dev, vg - H, va, T)
    gm = (ia_plus - ia_minus) / (2.0 * H)

    va_plus = evaluate_point(dev, vg, va + H, T)
    va_minus = evaluate_point(dev, vg, va - H, T)
    dIa_dVa = (va_plus - va_minus) / (2.0 * H)
    rp = 1.0 / dIa_dVa if dIa_dVa != 0.0 else float("inf")
    return gm, rp


def main() -> None:
    cfg = c.DeviceConfig()
    
    from vactube.io import load_tube

    tube_cfg = load_tube(str(CFG))
    dev = vt.Device(tube_cfg)
    T = tube_cfg.cathode_temperature_K

    print(f"Tube: {tube_cfg.name}")
    print(f"Cathode temperature: {T} K")
    print(f"Modules: {tube_cfg.modules}")
    print()

    rows = []
    with open(CSV, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            vg = float(row["vg_V"])
            va = float(row["va_V"])
            ia_ds = float(row["ia_A"])
            gm_ds = float(row["gm_S"])
            rp_ds = float(row["rp_ohm"])
            mu_ds = float(row["mu"])
            source = row["source_id"]

            ia_mod = evaluate_point(dev, vg, va, T)
            gm_mod, rp_mod = gm_rp(dev, vg, va, T)
            mu_mod = gm_mod * rp_mod if rp_mod != float("inf") else float("nan")

            def rel_err(mod, ref):
                return abs(mod - ref) / abs(ref) * 100.0 if ref != 0 else float("nan")

            rows.append(
                {
                    "source": source,
                    "vg": vg,
                    "va": va,
                    "ia_ds": ia_ds,
                    "ia_mod": ia_mod,
                    "ia_err": rel_err(ia_mod, ia_ds),
                    "gm_ds": gm_ds,
                    "gm_mod": gm_mod,
                    "gm_err": rel_err(gm_mod, gm_ds),
                    "rp_ds": rp_ds,
                    "rp_mod": rp_mod,
                    "rp_err": rel_err(rp_mod, rp_ds),
                    "mu_ds": mu_ds,
                    "mu_mod": mu_mod,
                    "mu_err": rel_err(mu_mod, mu_ds),
                }
            )

    
    print("Сравнение модели с даташитом ECC83/12AX7 (одна секция):")
    print()
    header = (
        f"{'source':<16} {'Vg':>6} {'Va':>6} "
        f"{'Ia_ds':>10} {'Ia_mod':>10} {'Ia_err%':>9} "
        f"{'gm_ds':>9} {'gm_mod':>9} {'gm_err%':>8} "
        f"{'rp_ds':>9} {'rp_mod':>9} {'rp_err%':>8} "
        f"{'mu_ds':>6} {'mu_mod':>7} {'mu_err%':>7}"
    )
    print(header)
    print("-" * len(header))
    for r in rows:
        print(
            f"{r['source']:<16} {r['vg']:>6.1f} {r['va']:>6.0f} "
            f"{r['ia_ds']:>10.6f} {r['ia_mod']:>10.6f} {r['ia_err']:>9.3f} "
            f"{r['gm_ds']:>9.6f} {r['gm_mod']:>9.6f} {r['gm_err']:>8.3f} "
            f"{r['rp_ds']:>9.0f} {r['rp_mod']:>9.0f} {r['rp_err']:>8.3f} "
            f"{r['mu_ds']:>6.0f} {r['mu_mod']:>7.2f} {r['mu_err']:>7.3f}"
        )
    print()
    print("Примечание: gm и rp модели посчитаны центральными разностями (шаг 1 мВ).")
    print("mu модели = gm_mod * rp_mod (аналогично даташиту).")


if __name__ == "__main__":
    main()
