"""Сравнение модели с оцифрованными анодными характеристиками ECC83/12AX7.

Загружает validation/reference_data/ecc83/plate_characteristics_ge.csv
(11 кривых, Vg = 0, -0.5, ..., -5.0 В, Va 0..470 В, Ia до 3.5 мА),
считает модель в тех же точках через Device::evaluate,
печатает таблицу (относительный RMSE и максимум отклонения по каждой кривой Vg),
строит график-наложение кривых даташита и модели.

Только сравнение. Подгонку не делать.
"""
from pathlib import Path

import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import vactube as vt
from vactube import _core as c
from vactube.io import load_tube

ROOT = Path(__file__).resolve().parent.parent
CSV = ROOT / "validation" / "reference_data" / "ecc83" / "plate_characteristics_ge.csv"
CFG = ROOT / "configs" / "tubes" / "ecc83_mullard.yaml"
REPORT_DIR = ROOT / "validation" / "reports"
OVERLAY_PNG = REPORT_DIR / "ecc83_curves_overlay.png"


EPS_FRAC = 0.01


def load_points(csv_path: Path):
    """Возвращает список словарей {vg, va, ia}."""
    points = []
    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            points.append({
                "vg": float(row["vg_V"]),
                "va": float(row["va_V"]),
                "ia": float(row["ia_A"]),
            })
    return points


def evaluate_point(dev: c.Device, vg: float, va: float, T: float) -> float:
    """Ток анода (А) в точке (Vg, Va) при температуре катода T."""
    op = dev.op(G=vg, A=va, T=T)
    r = dev.evaluate(op)
    return r.current("A")


def main() -> None:
    tube_cfg = load_tube(str(CFG))
    dev = vt.Device(tube_cfg)
    T = tube_cfg.cathode_temperature_K

    points = load_points(CSV)

    
    by_vg = {}
    for p in points:
        by_vg.setdefault(p["vg"], []).append(p)

    
    ia_max = max(p["ia"] for p in points)
    eps = EPS_FRAC * ia_max

    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    print("Сравнение модели с оцифрованными анодными характеристиками ECC83/12AX7")
    print(f"Конфиг: {CFG}")
    print(f"Точек: {len(points)}, кривых Vg: {len(by_vg)}")
    print(f"Температура катода: {T} K")
    print(f"Эпсилон (1% от max Ia): {eps:.6e} A")
    print()

    header = (
        f"{'Vg (В)':>7} {'точек':>7} {'Ia_max_ds (А)':>14} "
        f"{'RMSE_rel':>10} {'max_dev%':>10}"
    )
    print(header)
    print("-" * len(header))

    plt.figure(figsize=(10, 6))
    colors = plt.cm.tab10.colors

    for i, vg in enumerate(sorted(by_vg.keys())):
        pts = sorted(by_vg[vg], key=lambda p: p["va"])
        va_ds = [p["va"] for p in pts]
        ia_ds = [p["ia"] for p in pts]

        ia_mod = []
        ok_idx = []
        for j, p in enumerate(pts):
            try:
                im = evaluate_point(dev, p["vg"], p["va"], T)
                if im is not None and im == im:  
                    ia_mod.append(im)
                    ok_idx.append(j)
            except Exception:
                pass

        if len(ia_mod) == 0:
            print(f"{vg:>7.1f} {'0':>7} {'--':>14} {'--':>10} {'--':>10}")
            continue

        va_ok = [va_ds[j] for j in ok_idx]
        ia_ds_ok = [ia_ds[j] for j in ok_idx]

        
        se = [(im - ids) ** 2 for im, ids in zip(ia_mod, ia_ds_ok)]
        rmse = (sum(se) / len(se)) ** 0.5
        rmse_rel = rmse / max(ia_ds_ok) if max(ia_ds_ok) > 0 else float("nan")

        
        devs = [abs(im - ids) / max(ids, eps) for im, ids in zip(ia_mod, ia_ds_ok)]
        max_dev = max(devs) * 100.0

        print(
            f"{vg:>7.1f} {len(ok_idx):>7} {max(ia_ds_ok):>14.6e} "
            f"{rmse_rel:>10.6f} {max_dev:>10.3f}"
        )

        
        color = colors[i % len(colors)]
        plt.plot(va_ds, [x * 1e3 for x in ia_ds], "--", color=color, alpha=0.5,
                 label=f"Vg={vg} даташит" if i < 10 else None)
        plt.plot(va_ok, [x * 1e3 for x in ia_mod], "-", color=color,
                 label=f"Vg={vg} модель" if i < 10 else None)

    plt.xlabel("Va (В)")
    plt.ylabel("Ia (мА)")
    plt.title("ECC83/12AX7: оцифрованные кривые (даш) против модели (сплошная)")
    plt.legend(fontsize=7, ncol=2, loc="upper left")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(OVERLAY_PNG, dpi=150)
    plt.close()

    print()
    print(f"График-наложение сохранён: {OVERLAY_PNG}")
    print("Примечание: gm и rp не вычисляются (только сравнение Ia по точкам).")


if __name__ == "__main__":
    main()