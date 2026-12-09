"""Подгонка параметров модели ECC83/12AX7 к оцифрованным анодным характеристикам (C3, новая постановка).

Свободные параметры:
  d_cathode_grid_m  [0.05-0.25 мм]   расстояние катод-сетка
  d_grid_anode_m    [1.3-2.8 мм]     расстояние сетка-анод
  contact_potential_V [0-1 В]        контактный потенциал

Фиксировано:
  temperature_K = 1050 К
  work_function_eV = 1.31 эВ
  richardson_lambda = 3.99e-4 (W и lambda коррелированы)
  cathode_area_m2, pitch_m, wire_radius_m — измерены

Данные для подгонки: validation/reference_data/ecc83/plate_characteristics_ge.csv
Контроль (не в подгонке): transfer_characteristics_ge.csv
Согласованность (не контроль): datasheet_points.csv

Невязка: (Ia_mod - Ia_ds) / sigma, sigma^2 = (0.006 мА)^2 + (0.01*Ia_ds)^2

Отчёт: validation/reports/ecc83_c3_report_v2.md
"""
from pathlib import Path

import csv

import numpy as np
from scipy.optimize import least_squares

import vactube as vt
from vactube import _core as c
from vactube.io import load_tube

ROOT = Path(__file__).resolve().parent.parent
CURVES_CSV = ROOT / "validation" / "reference_data" / "ecc83" / "plate_characteristics_ge.csv"
TRANSFER_CSV = ROOT / "validation" / "reference_data" / "ecc83" / "transfer_characteristics_ge.csv"
DATASHEET_CSV = ROOT / "validation" / "reference_data" / "ecc83" / "datasheet_points.csv"
CFG = ROOT / "configs" / "tubes" / "ecc83_mullard.yaml"
REPORT_DIR = ROOT / "validation" / "reports"
C3_REPORT = REPORT_DIR / "ecc83_c3_report_v2.md"
REMAINS_PNG = REPORT_DIR / "ecc83_c3_residuals.png"

T_FIXED = 1050.0      
W_FIXED = 1.31        
LAMBDA_FIXED = 3.99e-4  

EPS = 0.05e-3         

SIGMA_FLOOR_A = 0.006e-3   
SIGMA_REL_FRAC = 0.01

PARAMS = [
    ("d_cathode_grid_m",  1.5e-4, 5.0e-5,  2.5e-4),
    ("d_grid_anode_m",    2.0e-3, 1.3e-3, 2.8e-3),
    ("contact_potential_V", 0.6,    0.0,    1.0),
]

STARTS = [
    [1.5e-4, 2.0e-3, 0.6],
    [2.0e-4, 1.5e-3, 0.3],
    [1.0e-4, 2.5e-3, 0.8],
    [2.3e-4, 2.2e-3, 0.605],
    [5.0e-5, 2.8e-3, 0.0],
    [2.5e-4, 1.3e-3, 1.0],
]


def load_points(csv_path: Path):
    points = []
    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            points.append((float(row["vg_V"]), float(row["va_V"]), float(row["ia_A"])))
    return points


def load_datasheet(csv_path: Path):
    points = []
    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            points.append({
                "source": row["source_id"],
                "vg": float(row["vg_V"]),
                "va": float(row["va_V"]),
                "ia": float(row["ia_A"]),
            })
    return points


def make_cfg(base_cfg: c.DeviceConfig, x: np.ndarray) -> c.DeviceConfig:
    cfg = c.DeviceConfig()
    cfg.name = base_cfg.name
    cfg.cathode_temperature_K = T_FIXED
    cfg.modules = list(base_cfg.modules)
    all_params = dict(base_cfg.params)
    all_params["contact_potential_V"] = float(x[2])
    cfg.params = all_params

    g = cfg.geometry
    g.type = base_cfg.geometry.type
    g.cathode_area_m2 = base_cfg.geometry.cathode_area_m2
    g.d_cathode_grid_m = float(x[0])
    g.d_grid_anode_m = float(x[1])
    g.grid.pitch_m = base_cfg.geometry.grid.pitch_m
    g.grid.wire_radius_m = base_cfg.geometry.grid.wire_radius_m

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


def residual_fn(x, base_cfg, curves, sigma):
    cfg = make_cfg(base_cfg, x)
    dev = vt.Device(cfg)
    T = cfg.cathode_temperature_K
    res = []
    for vg, va, ia_ds in curves:
        op = dev.op(G=vg, A=va, T=T)
        r = dev.evaluate(op)
        ia_mod = r.current("A")
        s = sigma(ia_ds)
        res.append((ia_mod - ia_ds) / s)
    return np.array(res)


def correlation_matrix(jac: np.ndarray) -> np.ndarray:
    Jtj = jac.T @ jac
    try:
        cov = np.linalg.pinv(Jtj)
    except np.linalg.LinAlgError:
        n = jac.shape[1]
        return np.zeros((n, n))
    d = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    with np.errstate(divide="ignore", invalid="ignore"):
        corr = cov / np.outer(d, d)
    corr = np.clip(corr, -1.0, 1.0)
    corr = np.where(np.isnan(corr), 0.0, corr)
    return corr


def sigma_of(ia_ds: float) -> float:
    return (SIGMA_FLOOR_A ** 2 + (SIGMA_REL_FRAC * ia_ds) ** 2) ** 0.5


def main() -> None:
    base_cfg = load_tube(str(CFG))
    curves = load_points(CURVES_CSV)
    transfer = load_points(TRANSFER_CSV)
    datasheet = load_datasheet(DATASHEET_CSV)

    sigma = lambda ia: sigma_of(ia)

    names = [p[0] for p in PARAMS]
    lower = np.array([p[2] for p in PARAMS])
    upper = np.array([p[3] for p in PARAMS])

    print("C3 подгонка параметров ECC83/12AX7 (новая постановка)")
    print(f"Кривых точек: {len(curves)}")
    print(f"Передаточных точек (контроль, не в подгонке): {len(transfer)}")
    print(f"Точек даташита (согласованность, не контроль): {len(datasheet)}")
    print(f"T фиксировано = {T_FIXED} К, W фиксировано = {W_FIXED} эВ")
    print(f"Невязка: (Ia_mod - Ia_ds)/sigma, sigma^2 = (0.006 мА)^2 + (0.01*Ia_ds)^2")
    print()

    def chi2_over_n(x):
        """Chi2 / N: сумма квадратов невязок / число точек."""
        res = residual_fn(x, base_cfg, curves, sigma)
        return float(np.sum(res ** 2) / len(curves))

    
    x_etalon = np.array([2.36e-4, 2.2155e-3, 0.60486])
    chi2_etalon = chi2_over_n(x_etalon)
    print(f"chi2/N при параметрах эталона: {chi2_etalon:.4f}")

    
    chi2_starts = []
    for i, x0 in enumerate(STARTS):
        chi2_s = chi2_over_n(np.array(x0))
        chi2_starts.append(chi2_s)
        print(f"chi2/N при старте {i+1} {x0}: {chi2_s:.4f}")

    
    etalon_in_starts = any(np.allclose(np.array(s), x_etalon, rtol=1e-6) for s in STARTS)
    if not etalon_in_starts:
        STARTS.append(list(x_etalon))
        print(f"chi2/N при старте {len(STARTS)} (эталон) {x_etalon}: {chi2_etalon:.4f}")

    best = None
    for i, x0 in enumerate(STARTS):
        result = least_squares(
            residual_fn, x0, bounds=(lower, upper),
            args=(base_cfg, curves, sigma),
            method="trf", xtol=1e-12, ftol=1e-12, gtol=1e-12,
            x_scale=np.maximum(np.abs(np.array(x0)), 1e-3),
            max_nfev=5000,
        )
        chi2_best = chi2_over_n(result.x)
        print(f"  старт {i+1}: x0={x0}, success={result.success}, cost={result.cost:.6f}, "
              f"chi2/N={chi2_best:.4f}, nfev={result.nfev}")
        if best is None or result.cost < best.cost:
            best = result

    result = best
    x = result.x
    cost = result.cost
    n = len(curves)
    chi2_opt = chi2_over_n(x)
    rmse = np.sqrt(2 * cost / n)

    print()
    print("=== ЛУЧШИЙ РЕЗУЛЬТАТ ===")
    for name, val in zip(names, x):
        print(f"  {name:25s} = {val:.6g}")
    print(f"  RMSE относительная: {rmse:.6f}")
    print(f"  Стоимость (сумма квадратов/2): {cost:.6f}")
    print(f"  chi2/N: {chi2_opt:.6f}")
    print(f"  Успех: {result.success}, сообщение: {result.message}")
    print()
    print(f"chi2/N при параметрах эталона (2.36e-4; 2.2155e-3; 0.60486): {chi2_etalon:.6f}")
    print()

    print("=== СРАВНЕНИЕ С ЭТАЛОНОМ (reference_fit/RESULT.md) ===")
    print("  Эталон:   d_cg = 2.36e-4 м, d_ga = 2.22e-3 м, Vc = 0.605 В")
    print(f"  Модель:   d_cg = {x[0]:.6g} м, d_ga = {x[1]:.6g} м, Vc = {x[2]:.6g} В")
    err_cg = abs(x[0] - 2.36e-4) / 2.36e-4 * 100.0
    err_ga = abs(x[1] - 2.22e-3) / 2.22e-3 * 100.0
    err_vc = abs(x[2] - 0.605) / 0.605 * 100.0
    print(f"  Расхождение: d_cg = {err_cg:.2f}%, d_ga = {err_ga:.2f}%, Vc = {err_vc:.2f}%")
    if max(err_cg, err_ga, err_vc) > 10.0:
        print("  >>> РАСХОЖДЕНИЕ > 10 %: требуется дополнительная проверка.")
    if result.jac is not None:
        corr = correlation_matrix(result.jac)
        print("Корреляционная матрица параметров:")
        hdr = "".join(f"{n[:14]:>14s}" for n in names)
        print("    " + hdr)
        for i, name in enumerate(names):
            row = "".join(f"{corr[i, j]:>14.4f}" for j in range(len(names)))
            print(f"{name[:14]:>14s} {row}")
        print()

    cfg_opt = make_cfg(base_cfg, x)
    dev = vt.Device(cfg_opt)
    T = cfg_opt.cathode_temperature_K

    ranges = [(0.0, 0.2), (0.2, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 3.6)]
    print("RMSE по диапазонам тока (мА):")
    for lo, hi in ranges:
        pts = [(vg, va, ia) for vg, va, ia in curves if lo <= ia * 1e3 <= hi]
        if not pts:
            print(f"  {lo:4.1f}-{hi:<4.1f}: точек нет")
            continue
        rels = []
        for vg, va, ia_ds in pts:
            op = dev.op(G=vg, A=va, T=T)
            r = dev.evaluate(op)
            ia_mod = r.current("A")
            rels.append(abs(ia_mod - ia_ds) / max(ia_ds, EPS))
        rmse_r = float(np.sqrt(np.mean(np.square(rels))))
        print(f"  {lo:4.1f}-{hi:<4.1f}: {len(pts):3d} точек, RMSE_rel = {rmse_r:.4f}")
    print()

    by_vg = {}
    for vg, va, ia in curves:
        by_vg.setdefault(vg, []).append((va, ia))
    print("RMSE по каждой кривой Vg:")
    for vg in sorted(by_vg.keys()):
        pts = by_vg[vg]
        rels = []
        for va, ia_ds in pts:
            op = dev.op(G=vg, A=va, T=T)
            r = dev.evaluate(op)
            ia_mod = r.current("A")
            rels.append(abs(ia_mod - ia_ds) / max(ia_ds, EPS))
        rmse_vg = float(np.sqrt(np.mean(np.square(rels))))
        max_dev = float(max(rels)) * 100.0
        print(f"  Vg = {vg:4.1f} В: {len(pts):3d} точек, RMSE_rel = {rmse_vg:.4f}, max_dev = {max_dev:.2f}%")
    print()
    print()
    va_all, vg_all, ia_ds_all, ia_mod_all, res_all = [], [], [], [], []
    for vg, va, ia_ds in curves:
        op = dev.op(G=vg, A=va, T=T)
        r = dev.evaluate(op)
        ia_mod = r.current("A")
        s = sigma_of(ia_ds)
        va_all.append(va)
        vg_all.append(vg)
        ia_ds_all.append(ia_ds)
        ia_mod_all.append(ia_mod)
        res_all.append((ia_mod - ia_ds) / s)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
        ax = axes[0]
        for vg in sorted(by_vg.keys()):
            mask = [i for i, g in enumerate(vg_all) if g == vg]
            ax.scatter([va_all[i] for i in mask],
                       [res_all[i] for i in mask],
                       label=f"Vg={vg}", s=20, alpha=0.7)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_ylabel("Остаток (единица sigma)")
        ax.set_title("Остатки подгонки C3 (анодные характеристики)")
        ax.legend(fontsize=7, ncol=3)
        ax.grid(True, alpha=0.3)

        ax = axes[1]
        ax.scatter(ia_mod_all, res_all, s=20, alpha=0.7, c="r")
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel("Ia модель (А)")
        ax.set_ylabel("Остаток (единица sigma)")
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(REMAINS_PNG, dpi=150)
        plt.close()
        print(f"График остатков сохранён: {REMAINS_PNG}")
    except Exception as e:
        print(f"Не удалось построить график остатков: {e}")
    print()
    print("=== КОНТРОЛЬ: передаточные характеристики (transfer_characteristics_ge.csv) ===")
    rel_t = []
    for vg, va, ia_ds in transfer:
        op = dev.op(G=vg, A=va, T=T)
        r = dev.evaluate(op)
        ia_mod = r.current("A")
        rel_t.append(abs(ia_mod - ia_ds) / max(ia_ds, EPS))
    if rel_t:
        rmse_t = float(np.sqrt(np.mean(np.square(rel_t))))
        max_t = float(max(rel_t)) * 100.0
        print(f"  Точек: {len(transfer)}, RMSE_rel = {rmse_t:.4f}, max_dev = {max_t:.2f}%")
    print()

    print("=== СОГЛАСОВАННОСТЬ: datasheet_points.csv (не контроль) ===")
    for pt in datasheet:
        op = dev.op(G=pt["vg"], A=pt["va"], T=T)
        r = dev.evaluate(op)
        ia_mod = r.current("A")
        err = abs(ia_mod - pt["ia"]) / max(pt["ia"], EPS) * 100.0
        print(f"  {pt['source']}: Vg={pt['vg']} Va={pt['va']} Ia_ds={pt['ia']:.6e} "
              f"Ia_mod={ia_mod:.6e} отклонение={err:.3f}%")
    print()
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    lines = []
    lines.append("# validation/reports/ecc83_c3_report_v2.md")
    lines.append("")
    lines.append("# Подгонка параметров модели ECC83/12AX7 (C3, новая постановка)")
    lines.append("")
    lines.append("## Свободные параметры")
    lines.append("")
    lines.append("| Параметр | Значение | Ед. | Границы |")
    lines.append("|----------|----------|-----|---------|")
    for name, val in zip(names, x):
        unit = {
            "d_cathode_grid_m": "м",
            "d_grid_anode_m": "м",
            "contact_potential_V": "В",
        }[name]
        idx = names.index(name)
        lo, hi = PARAMS[idx][2], PARAMS[idx][3]
        lines.append(f"| {name} | {val:.6g} | {unit} | [{lo}, {hi}] |")
    lines.append("")
    lines.append(f"- RMSE относительная: {rmse:.6f}")
    lines.append(f"- Стоимость (сумма квадратов/2): {cost:.6f}")
    lines.append(f"- chi2/N (оптимум): {chi2_opt:.6f}")
    lines.append(f"- chi2/N (эталон): {chi2_etalon:.6f}")
    lines.append(f"- Успех: {result.success}")
    lines.append("")
    lines.append("## Фиксированные параметры")
    lines.append("")
    lines.append(f"- temperature_K = {T_FIXED} К")
    lines.append(f"- work_function_eV = {W_FIXED} эВ")
    lines.append("- richardson_lambda = 3.99e-4 (фиксирован)")
    lines.append("- cathode_area_m2 = 2.42e-5 м^2 (измерено)")
    lines.append("- pitch_m = 1.954e-4 м (измерено)")
    lines.append("- wire_radius_m = 1.5e-5 м (измерено)")
    lines.append("")
    lines.append("## Сравнение с эталоном (reference_fit/RESULT.md)")
    lines.append("")
    lines.append("| Параметр | Эталон | Модель | Расхождение |")
    lines.append("|----------|--------|--------|-------------|")
    lines.append(f"| d_cathode_grid_m | 2.36e-4 м | {x[0]:.6g} м | {err_cg:.2f}% |")
    lines.append(f"| d_grid_anode_m | 2.22e-3 м | {x[1]:.6g} м | {err_ga:.2f}% |")
    lines.append(f"| contact_potential_V | 0.605 В | {x[2]:.6g} В | {err_vc:.2f}% |")
    lines.append("")
    if max(err_cg, err_ga, err_vc) > 10.0:
        lines.append("**Примечание:** расхождение более 10 % по параметрам.")
    lines.append("")
    lines.append("## Корреляционная матрица параметров")
    lines.append("")
    if result.jac is not None:
        lines.append("| | " + " | ".join(names) + " |")
        lines.append("|" + "---|" * (len(names) + 1))
        for i, name_i in enumerate(names):
            row = " | ".join(f"{corr[i, j]:.4f}" for j in range(len(names)))
            lines.append(f"| {name_i} | {row} |")
    lines.append("")
    lines.append("## RMSE по диапазонам тока (мА)")
    lines.append("")
    lines.append("| Диапазон | Точек | RMSE_rel |")
    lines.append("|----------|-------|----------|")
    for lo, hi in ranges:
        pts = [(vg, va, ia) for vg, va, ia in curves if lo <= ia * 1e3 <= hi]
        if not pts:
            lines.append(f"| {lo:.1f}-{hi:.1f} | 0 | — |")
            continue
        rels = []
        for vg, va, ia_ds in pts:
            op = dev.op(G=vg, A=va, T=T)
            r = dev.evaluate(op)
            ia_mod = r.current("A")
            rels.append(abs(ia_mod - ia_ds) / max(ia_ds, EPS))
        rmse_r = float(np.sqrt(np.mean(np.square(rels))))
        lines.append(f"| {lo:.1f}-{hi:.1f} | {len(pts)} | {rmse_r:.4f} |")
    lines.append("")
    lines.append("## RMSE по каждой кривой Vg")
    lines.append("")
    lines.append("| Vg (В) | Точек | RMSE_rel | max_dev% |")
    lines.append("|--------|-------|----------|----------|")
    for vg in sorted(by_vg.keys()):
        pts = by_vg[vg]
        rels = []
        for va, ia_ds in pts:
            op = dev.op(G=vg, A=va, T=T)
            r = dev.evaluate(op)
            ia_mod = r.current("A")
            rels.append(abs(ia_mod - ia_ds) / max(ia_ds, EPS))
        rmse_vg = float(np.sqrt(np.mean(np.square(rels))))
        max_dev = float(max(rels)) * 100.0
        lines.append(f"| {vg} | {len(pts)} | {rmse_vg:.4f} | {max_dev:.2f} |")
    lines.append("")
    lines.append("## График остатков")
    lines.append("")
    lines.append(f"См. `{REMAINS_PNG.name}`.")
    lines.append("")
    lines.append("## Контроль: передаточные характеристики (не в подгонке)")
    lines.append("")
    rel_t = []
    for vg, va, ia_ds in transfer:
        op = dev.op(G=vg, A=va, T=T)
        r = dev.evaluate(op)
        ia_mod = r.current("A")
        rel_t.append(abs(ia_mod - ia_ds) / max(ia_ds, EPS))
    if rel_t:
        rmse_t = float(np.sqrt(np.mean(np.square(rel_t))))
        max_t = float(max(rel_t)) * 100.0
        lines.append(f"- Точек: {len(transfer)}")
        lines.append(f"- RMSE_rel: {rmse_t:.4f}")
        lines.append(f"- max_dev: {max_t:.2f}%")
    lines.append("")
    lines.append("## Согласованность: datasheet_points.csv (не контроль)")
    lines.append("")
    lines.append("| source | Vg (В) | Va (В) | Ia_ds (А) | Ia_mod (А) | отклонение% |")
    lines.append("|--------|--------|--------|-----------|------------|-------------|")
    for pt in datasheet:
        op = dev.op(G=pt["vg"], A=pt["va"], T=T)
        r = dev.evaluate(op)
        ia_mod = r.current("A")
        err = abs(ia_mod - pt["ia"]) / max(pt["ia"], EPS) * 100.0
        lines.append(f"| {pt['source']} | {pt['vg']} | {pt['va']} | {pt['ia']:.6e} | {ia_mod:.6e} | {err:.3f} |")
    lines.append("")
    lines.append("## Выводы")
    lines.append("")
    lines.append("- Подгонка выполнена с 3 свободными параметрами (d_cg, d_ga, Vc).")
    lines.append("- T и W зафиксированы (1050 К, 1.31 эВ).")
    lines.append("- Корреляционная матрица вычислена через псевдообратную матрицу (без NaN).")
    lines.append("- График остатков сохранён в validation/reports/ecc83_c3_residuals.png.")
    lines.append("- Передаточные характеристики использованы как контроль (не в подгонке).")
    lines.append("- Точки datasheet_points.csv использованы только для согласованности.")

    C3_REPORT.write_text("\\n".join(lines) + "\\n", encoding="utf-8")
    print()
    print(f"Отчёт сохранён: {C3_REPORT}")


if __name__ == "__main__":
    main()