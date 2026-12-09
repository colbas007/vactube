"""Схемные решатели вокруг vactube.Device (этап C2).

Решает стационарную рабочую точку каскада с общим катодом фиксированной
точкой по току анода, считает малосигнальные параметры (gm, rp, mu) и
коэффициент усиления. Все напряжения --- относительно катода (кроме питания
Vb, которое задаётся по земле).

Пример:
    dev = load_tube("configs/tubes/ecc83_mullard.yaml")
    op, J = operating_point_common_cathode(dev, Vb=250.0, Ra=100e3, Rk=1.5e3, Vg_dc=0.0)
    gm, rp, mu = small_signal(dev, op)
    Av = voltage_gain_no_cathode_bypass(mu, rp, Ra, Rk)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Tuple

from . import _core as c


@dataclass
class OperatingPointResult:
    """Результат решения рабочей точки каскада."""
    op: c.OperatingPoint
    ia: float
    vgk: float
    vak: float
    vk: float
    converged: bool
    iterations: int


def _tube_ia(dev: c.Device, vg: float, va: float, T: float = 1050.0) -> float:
    """Ток анода лампы при заданных напряжениях (через Device::evaluate)."""
    op = dev.op(G=vg, A=va, T=T)
    res = dev.evaluate(op)
    return float(res.current("A"))


def operating_point_common_cathode(
    dev: c.Device,
    Vb: float,
    Ra: float,
    Rk: float,
    Vg_dc: float = 0.0,
    T: float = 1050.0,
    max_iter: int = 200,
    tol: float = 1e-12,
    initial_ia: float | None = None,
) -> Tuple[OperatingPointResult, List[List[float]]]:
    """Решить рабочую точку каскада с общим катодом.

    Схема: питание Vb -> Ra -> анод; катод -> Rk -> земля; сетка через Vg_dc
    относительно земли (т.е. Vgk = Vg_dc - Vk).

    Уравнения (фиксированная точка по Ia):
        Ia = tube_ia(Vgk, Va)
        Vk = Ia * Rk
        Vgk = Vg_dc - Vk
        Va = Vb - Ia * Ra

    Возвращает (OperatingPointResult, J) где J --- якобиан Device в точке.
    """
    if Ra <= 0.0 or Rk < 0.0:
        raise ValueError("Ra должен быть положительным, Rk — неотрицательным")
    if Vb < 0.0:
        raise ValueError("Vb должен быть неотрицательным")

    ia = min(max(Vb / Ra, 0.0), 1.0e-3)
    if initial_ia is not None:
        ia = min(max(initial_ia, 0.0), 1.0e-3)

    for it in range(max_iter):
        vk = ia * Rk
        vgk = Vg_dc - vk
        va = Vb - ia * Ra
        op = dev.op(G=vgk, A=va, T=T)
        ia_tube = float(dev.evaluate(op).current("A"))
        residual = ia - ia_tube

        if abs(residual) < tol * max(1.0, abs(ia)):
            break

        J = dev.jacobian(op)
        g_index = dev.electrode_index(c.Role.Grid)
        a_index = dev.electrode_index(c.Role.Anode)
        dIa_dvg = J[a_index][g_index]
        dIa_dva = J[a_index][a_index]
        residual_derivative = 1.0 - (-Rk * dIa_dvg - Ra * dIa_dva)

        if abs(residual_derivative) > 1e-15:
            step = residual / residual_derivative
        else:
            step = residual

        damping = 1.0
        while damping >= 1.0e-4:
            ia_candidate = ia - damping * step
            if ia_candidate >= 0.0:
                ia = ia_candidate
                break
            damping *= 0.5
        else:
            raise RuntimeError("Не удалось найти допустимый шаг Ньютона")

    vk = ia * Rk
    vgk = Vg_dc - vk
    va = Vb - ia * Ra

    op = dev.op(G=vgk, A=va, T=T)
    res = dev.evaluate(op)
    J = dev.jacobian(op)
    ia_residual = float(res.current("A"))

    return (
        OperatingPointResult(
            op=op,
            ia=ia_residual,
            vgk=vgk,
            vak=va - vk,
            vk=vk,
            converged=abs(ia - ia_residual) < tol * max(1.0, abs(ia)),
            iterations=it + 1,
        ),
        J,
    )


def small_signal(dev: c.Device, op: c.OperatingPoint) -> Tuple[float, float, float]:
    """Вернуть gm, rp и μ в заданной рабочей точке."""
    J = dev.jacobian(op)
    g_index = dev.electrode_index(c.Role.Grid)
    a_index = dev.electrode_index(c.Role.Anode)
    gm = float(J[a_index][g_index])
    gp = float(J[a_index][a_index])
    if gp <= 0.0:
        raise ValueError("Дифференциальная проводимость анода должна быть положительной")
    rp = 1.0 / gp
    mu = gm * rp
    return gm, rp, mu


def voltage_gain_no_cathode_bypass(
    mu: float,
    rp: float,
    Ra: float,
    Rk: float,
) -> float:
    """Напряжение усиления с ненулевым сопротивлением катода."""
    if Ra < 0.0 or Rk < 0.0 or rp <= 0.0:
        raise ValueError("rp должен быть положительным, Ra и Rk — неотрицательными")
    return -mu * Ra / (rp + Ra + (mu + 1.0) * Rk)


def voltage_gain_cathode_bypass(mu: float, rp: float, Ra: float) -> float:
    """Напряжение усиления с идеальным обходом катода."""
    if Ra < 0.0 or rp <= 0.0:
        raise ValueError("rp должен быть положительным, Ra — неотрицательным")
    return -mu * Ra / (rp + Ra)


def miller_input_capacitance(C_gk: float, C_ga: float, voltage_gain: float) -> float:
    """Входная ёмкость с учётом эффекта Миллера."""
    if C_gk < 0.0 or C_ga < 0.0:
        raise ValueError("Ёмкости должны быть неотрицательными")
    return C_gk + C_ga * (1.0 + abs(voltage_gain))