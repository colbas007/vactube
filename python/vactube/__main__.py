"""CLI для vactube (этап C5).

Примеры:
    python -m vactube curves configs/tubes/ecc83_mullard.yaml --vg 0 -1 -2 --va 0:400:2 --csv out.csv --plot
    python -m vactube op configs/tubes/ecc83_mullard.yaml --vg -1 --va 250 --T 1050
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

from . import _core as c
from . import circuits
from .io import load_tube


def _parse_range(s: str) -> tuple[float, float, float]:
    """Разобрать строку "min:max:step" в кортеж (vmin, vmax, step)."""
    parts = s.split(":")
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(
            f"ожидается формат min:max:step, получено: {s}"
        )
    return float(parts[0]), float(parts[1]), float(parts[2])


def cmd_curves(args: argparse.Namespace) -> int:
    """Построить анодные характеристики Ia(Va) для списка Vg."""
    cfg = load_tube(args.tube, args.materials_dir)
    dev = c.Device(cfg)

    vgs = [float(v) for v in args.vg]
    vmin, vmax, vstep = args.va
    vas = np.arange(vmin, vmax + 0.5 * vstep, vstep)

    T = args.T

    rows = []
    header = ["Va_V"] + [f"Vg={vg:+.1f}_Ia_A" for vg in vgs]
    rows.append(header)

    for va in vas:
        row = [f"{va:+.4f}"]
        for vg in vgs:
            op = dev.op(G=vg, A=va, T=T)
            res = dev.evaluate(op)
            ia = float(res.current("A"))
            row.append(f"{ia:.10e}")
        rows.append(row)

    if args.csv:
        csv_path = Path(args.csv)
        with csv_path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            writer.writerows(rows)
        print(f"CSV zapisano: {csv_path}")

    if args.plot:
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            print("matplotlib не установлен -- график пропущен", file=sys.stderr)
        else:
            for i, vg in enumerate(vgs):
                ia_col = [float(r[i + 1]) for r in rows[1:]]
                plt.plot([float(r[0]) for r in rows[1:]], ia_col, label=f"Vg={vg:+.1f} V")
            plt.xlabel("Va (V)")
            plt.ylabel("Ia (A)")
            plt.title(f"Anode characteristics: {cfg.name}")
            plt.grid(True, alpha=0.3)
            plt.legend()
            plt.tight_layout()
            plot_path = Path(args.plot)
            plt.savefig(plot_path, dpi=150)
            print(f"График сохранён: {plot_path}")

    if not args.csv and not args.plot:
        for row in rows:
            print("\t".join(row))

    return 0


def cmd_op(args: argparse.Namespace) -> int:
    """Вычислить рабочую точку в одной точке."""
    cfg = load_tube(args.tube, args.materials_dir)
    dev = c.Device(cfg)

    op = dev.op(G=args.vg, A=args.va, T=args.T)
    res = dev.evaluate(op)
    J = dev.jacobian(op)

    gm = J[2][1]
    gp = J[2][2]
    rp = 1.0 / gp if gp != 0 else float("inf")
    mu = gm * rp

    print(f"Tube: {cfg.name}")
    print(f"  Vg = {args.vg:+.3f} V, Va = {args.va:+.3f} V, T = {args.T:.1f} K")
    print(f"  Ia = {float(res.current('A')):.10e} A")
    print(f"  Ig = {float(res.current('G')) if 'G' in res.electrode_names else 0.0:.10e} A")
    print(f"  gm = {gm:.6e} S")
    print(f"  rp = {rp:.6e} Ohm")
    print(f"  mu = {mu:.6f}")
    if res.c:
        print(f"  C_gk = {abs(res.c[0][1]):.6e} F")
        print(f"  C_ga = {abs(res.c[1][2]):.6e} F")
        print(f"  C_ak = {abs(res.c[0][2]):.6e} F")
    print(f"  jacobian_method = {dev.jacobian_method()}")
    return 0


def cmd_stage(args: argparse.Namespace) -> int:
    """Решить рабочую точку каскада с общим катодом."""
    cfg = load_tube(args.tube, args.materials_dir)
    dev = c.Device(cfg)

    result, J = circuits.operating_point_common_cathode(
        dev, Vb=args.Vb, Ra=args.Ra, Rk=args.Rk, Vg_dc=args.Vg_dc, T=args.T
    )

    gm, rp, mu = circuits.small_signal(dev, result.op)
    Av_nb = circuits.voltage_gain_no_cathode_bypass(mu, rp, args.Ra, args.Rk)
    Av_cb = circuits.voltage_gain_cathode_bypass(mu, rp, args.Ra)

    print(f"Tube: {cfg.name}")
    print(f"  Vb = {args.Vb:.1f} V, Ra = {args.Ra:.0f} Ohm, Rk = {args.Rk:.0f} Ohm")
    print(f"  Vg_dc = {args.Vg_dc:+.3f} V, T = {args.T:.1f} K")
    print(f"  Converged: {result.converged} (iterations = {result.iterations})")
    print(f"  Ia = {result.ia:.10e} A")
    print(f"  Vgk = {result.vgk:+.4f} V")
    print(f"  Vak = {result.vak:+.4f} V")
    print(f"  Vk = {result.vk:+.4f} V")
    print(f"  gm = {gm:.6e} S, rp = {rp:.6e} Ohm, mu = {mu:.4f}")
    print(f"  Av (no bypass) = {Av_nb:.4f}")
    print(f"  Av (cathode bypass) = {Av_cb:.4f}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="vactube", description="vactube CLI")
    sub = parser.add_subparsers(dest="command", required=True)

    p_curves = sub.add_parser("curves", help="Анодные характеристики Ia(Va)")
    p_curves.add_argument("tube", help="Путь к YAML конфигу лампы")
    p_curves.add_argument("--vg", nargs="+", type=float, required=True,
                          help="Список напряжений сетки Vg (В)")
    p_curves.add_argument("--va", type=_parse_range, default="0:400:10",
                          help="Диапазон Va в формате min:max:step")
    p_curves.add_argument("--T", type=float, default=1050.0,
                          help="Температура катода (K)")
    p_curves.add_argument("--csv", help="Путь к выходному CSV")
    p_curves.add_argument("--plot", help="Путь к выходному PNG графика")
    p_curves.add_argument("--materials-dir", help="Каталог с материалами")
    p_curves.set_defaults(func=cmd_curves)

    p_op = sub.add_parser("op", help="Рабочая точка в одной точке")
    p_op.add_argument("tube", help="Путь к YAML конфигу лампы")
    p_op.add_argument("--vg", type=float, required=True, help="Напряжение сетки (V)")
    p_op.add_argument("--va", type=float, required=True, help="Напряжение анода (V)")
    p_op.add_argument("--T", type=float, default=1050.0, help="Температура катода (K)")
    p_op.add_argument("--materials-dir", help="Каталог с материалами")
    p_op.set_defaults(func=cmd_op)

    p_stage = sub.add_parser("stage", help="Каскад с общим катодом (Ньютон)")
    p_stage.add_argument("tube", help="Путь к YAML конфигу лампы")
    p_stage.add_argument("--Vb", type=float, required=True, help="Питание (V)")
    p_stage.add_argument("--Ra", type=float, required=True, help="Нагрузка анода (Ohm)")
    p_stage.add_argument("--Rk", type=float, required=True, help="Разряд катода (Ohm)")
    p_stage.add_argument("--Vg-dc", type=float, default=0.0,
                         help="Постоянное напряжение сетки относительно земли (V)")
    p_stage.add_argument("--T", type=float, default=1050.0, help="Температура катода (K)")
    p_stage.add_argument("--materials-dir", help="Каталог с материалами")
    p_stage.set_defaults(func=cmd_stage)

    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())