"""Пример C4: экспорт модели лампы в табличную SPICE-модель (.subckt).

Запуск:
    python examples/05_spice_export.py
"""

from pathlib import Path
from vactube import load_tube
from vactube.spice_export import spice_subckt_from_tube


def main():
    out = Path("ecc83.sub")
    spice_subckt_from_tube(
        "configs/tubes/ecc83_mullard.yaml",
        name="ECC83",
        path=out,
        vg_range=(-5.0, 0.0, 1.0),
        va_range=(0.0, 400.0, 10.0),
        T=1050.0,
        include_capacitances=True,
    )
    print(f"SPICE subckt saved to: {out.resolve()}")
    print("Первые 20 строк:")
    with open(out, encoding="utf-8") as f:
        for i, line in enumerate(f):
            if i >= 20:
                break
            print(line.rstrip())


if __name__ == "__main__":
    main()
