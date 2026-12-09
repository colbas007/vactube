"""Подгонка физических параметров устройства к анодным характеристикам (C3)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Mapping, Optional, Sequence, Union

import numpy as np

from . import _core as c


@dataclass
class FitResult:
    parameters: dict[str, float]
    cost: float
    chi2_per_point: float
    success: bool
    message: str
    correlation: np.ndarray
    warnings: list[str]
    residual_jacobian: np.ndarray


_PARAMETER_NAMES = {
    "d_cathode_grid_m",
    "d_grid_anode_m",
    "cathode_area_m2",
    "work_function_eV",
    "cathode_temperature_K",
    "contact_potential_V",
    "mu",
}
_POSITIVE_PARAMETERS = _PARAMETER_NAMES - {"contact_potential_V"}


def _copy_device_config(base: c.DeviceConfig) -> c.DeviceConfig:
    cfg = c.DeviceConfig()
    cfg.name = base.name
    cfg.cathode_temperature_K = base.cathode_temperature_K
    cfg.modules = list(base.modules)
    cfg.params = dict(base.params)

    cfg.geometry.type = base.geometry.type
    cfg.geometry.cathode_area_m2 = base.geometry.cathode_area_m2
    cfg.geometry.d_cathode_grid_m = base.geometry.d_cathode_grid_m
    cfg.geometry.d_grid_anode_m = base.geometry.d_grid_anode_m
    cfg.geometry.grid.pitch_m = base.geometry.grid.pitch_m
    cfg.geometry.grid.wire_radius_m = base.geometry.grid.wire_radius_m
    planes = []
    for source in base.geometry.planes:
        plane = c.ElectrodePlane()
        plane.electrode = source.electrode
        plane.x_m = source.x_m
        plane.grid.pitch_m = source.grid.pitch_m
        plane.grid.wire_radius_m = source.grid.wire_radius_m
        planes.append(plane)
    cfg.geometry.planes = planes

    electrodes = []
    for source in base.electrodes:
        electrode = c.Electrode()
        electrode.name = source.name
        electrode.role = source.role
        material = c.Material()
        material.name = source.material.name
        material.work_function_eV = source.material.work_function_eV
        material.richardson_lambda = source.material.richardson_lambda
        material.secondary_yield_max = source.material.secondary_yield_max
        material.secondary_e_max_eV = source.material.secondary_e_max_eV
        material.thermal_conductivity = source.material.thermal_conductivity
        electrode.material = material
        electrodes.append(electrode)
    cfg.electrodes = electrodes
    return cfg


def _current_value(cfg: c.DeviceConfig, name: str) -> float:
    if name == "d_cathode_grid_m":
        if cfg.geometry.planes:
            return _plane_distance(cfg, "K", "G")
        return cfg.geometry.d_cathode_grid_m
    if name == "d_grid_anode_m":
        if cfg.geometry.planes:
            return _plane_distance(cfg, "G", "A")
        return cfg.geometry.d_grid_anode_m
    if name == "cathode_area_m2":
        return cfg.geometry.cathode_area_m2
    if name == "cathode_temperature_K":
        return cfg.cathode_temperature_K
    if name == "contact_potential_V":
        return cfg.params.get("contact_potential_V", 0.0)
    if name == "mu":
        if name in cfg.params:
            return cfg.params[name]
        geometry = c.Geometry()
        geometry.type = cfg.geometry.type
        geometry.cathode_area_m2 = cfg.geometry.cathode_area_m2
        geometry.d_cathode_grid_m = cfg.geometry.d_cathode_grid_m
        geometry.d_grid_anode_m = cfg.geometry.d_grid_anode_m
        geometry.grid.pitch_m = cfg.geometry.grid.pitch_m
        geometry.grid.wire_radius_m = cfg.geometry.grid.wire_radius_m
        if cfg.geometry.planes:
            geometry.d_cathode_grid_m = _plane_distance(cfg, "K", "G")
            geometry.d_grid_anode_m = _plane_distance(cfg, "G", "A")
            grid = cfg.geometry.planes[_plane_index(cfg, "G")].grid
            if grid.pitch_m > 0.0:
                geometry.grid = grid
        return c.amplification_factor_planar(geometry)
    if name == "work_function_eV":
        for electrode in cfg.electrodes:
            if electrode.role == c.Role.Cathode:
                return electrode.material.work_function_eV
    raise KeyError(f"Неизвестный параметр подгонки: {name}")


def _plane_index(cfg: c.DeviceConfig, electrode: str) -> int:
    for index, plane in enumerate(cfg.geometry.planes):
        if plane.electrode == electrode:
            return index
    raise ValueError(f"Plane-геометрия не содержит плоскость {electrode}")


def _plane_distance(cfg: c.DeviceConfig, start: str, end: str) -> float:
    start_x = cfg.geometry.planes[_plane_index(cfg, start)].x_m
    end_x = cfg.geometry.planes[_plane_index(cfg, end)].x_m
    return end_x - start_x


def _set_value(cfg: c.DeviceConfig, name: str, value: float) -> None:
    if name == "d_cathode_grid_m":
        if cfg.geometry.planes:
            planes = list(cfg.geometry.planes)
            cathode_index = _plane_index(cfg, "K")
            grid_index = _plane_index(cfg, "G")
            anode_index = _plane_index(cfg, "A")
            cathode_x = planes[cathode_index].x_m
            grid_x = cathode_x + value
            grid_anode_distance = (
                planes[anode_index].x_m - planes[grid_index].x_m
            )
            planes[grid_index].x_m = grid_x
            planes[anode_index].x_m = grid_x + grid_anode_distance
            cfg.geometry.planes = planes
        cfg.geometry.d_cathode_grid_m = value
    elif name == "d_grid_anode_m":
        if cfg.geometry.planes:
            planes = list(cfg.geometry.planes)
            grid_index = _plane_index(cfg, "G")
            anode_index = _plane_index(cfg, "A")
            planes[anode_index].x_m = planes[grid_index].x_m + value
            cfg.geometry.planes = planes
        cfg.geometry.d_grid_anode_m = value
    elif name == "cathode_area_m2":
        cfg.geometry.cathode_area_m2 = value
    elif name == "cathode_temperature_K":
        cfg.cathode_temperature_K = value
    elif name == "work_function_eV":
        found = False
        for electrode in cfg.electrodes:
            if electrode.role == c.Role.Cathode:
                electrode.material.work_function_eV = value
                found = True
        if not found:
            raise ValueError("Конфигурация не содержит катод")
    else:
        params = dict(cfg.params)
        params[name] = value
        cfg.params = params


def _normalise_points(
    points: Iterable[Union[Sequence[float], Mapping[str, float]]],
) -> list[tuple[float, float, float]]:
    normalised: list[tuple[float, float, float]] = []
    for index, point in enumerate(points):
        if isinstance(point, Mapping):
            try:
                values = (float(point["vg_V"]), float(point["va_V"]), float(point["ia_A"]))
            except KeyError as exc:
                raise ValueError(
                    f"Точка {index} должна содержать vg_V, va_V и ia_A"
                ) from exc
        else:
            try:
                raw_values = tuple(point)
            except TypeError as exc:
                raise ValueError(f"Точка {index} должна содержать три значения") from exc
            if len(raw_values) != 3:
                raise ValueError(f"Точка {index} должна содержать ровно три значения")
            values = tuple(float(value) for value in raw_values)
        if not np.isfinite(values).all():
            raise ValueError(f"Точка {index} содержит NaN или бесконечность")
        normalised.append(values)
    if not normalised:
        raise ValueError("Набор точек для подгонки пуст")
    return normalised


def _normalise_bounds(
    names: Sequence[str],
    bounds: Optional[Mapping[str, Sequence[float]]],
) -> tuple[np.ndarray, np.ndarray]:
    if bounds is None:
        raise ValueError(
            "Укажите конечные физические границы для каждого подгоняемого параметра"
        )
    if not isinstance(bounds, Mapping):
        raise TypeError("bounds должен быть отображением имя -> (нижняя, верхняя)")
    if any(not isinstance(name, str) for name in bounds):
        raise TypeError("Имена параметров в bounds должны быть строками")
    unknown = sorted(set(bounds) - set(names))
    missing = [name for name in names if name not in bounds]
    if unknown:
        raise ValueError(f"Границы заданы для неподгоняемых параметров: {', '.join(unknown)}")
    if missing:
        raise ValueError(f"Не заданы границы параметров: {', '.join(missing)}")

    lower_values = []
    upper_values = []
    for name in names:
        try:
            pair = tuple(bounds[name])
        except TypeError as exc:
            raise ValueError(f"Границы для {name} должны быть парой чисел") from exc
        if len(pair) != 2:
            raise ValueError(f"Границы для {name} должны быть парой чисел")
        lower, upper = (float(value) for value in pair)
        if not np.isfinite(lower) or not np.isfinite(upper) or lower >= upper:
            raise ValueError(f"Границы для {name} должны быть конечными и возрастающими")
        if name in _POSITIVE_PARAMETERS and (lower <= 0.0 or upper <= 0.0):
            raise ValueError(f"Параметр {name} должен иметь положительную область")
        lower_values.append(lower)
        upper_values.append(upper)
    return np.asarray(lower_values), np.asarray(upper_values)


def _correlation_from_jacobian(
    jacobian: np.ndarray,
) -> tuple[np.ndarray, int]:
    parameter_count = jacobian.shape[1]
    correlation = np.eye(parameter_count)
    if not jacobian.size:
        return correlation, 0

    _, singular_values, right_vectors = np.linalg.svd(jacobian, full_matrices=False)
    if singular_values.size == 0:
        return correlation, 0
    threshold = (
        np.finfo(float).eps
        * max(jacobian.shape)
        * singular_values[0]
    )
    identifiable = singular_values > threshold
    rank = int(np.count_nonzero(identifiable))
    inverse_variances = np.zeros_like(singular_values)
    inverse_variances[identifiable] = 1.0 / singular_values[identifiable] ** 2
    covariance = (right_vectors.T * inverse_variances) @ right_vectors
    standard_deviations = np.sqrt(np.maximum(np.diag(covariance), 0.0))
    denominator = np.outer(standard_deviations, standard_deviations)
    valid = denominator > 0.0
    correlation[valid] = covariance[valid] / denominator[valid]
    np.clip(correlation, -1.0, 1.0, out=correlation)
    return correlation, rank


def fit_parameters(
    dev_or_cfg: Union[c.Device, c.DeviceConfig],
    points: Iterable[Union[Sequence[float], Mapping[str, float]]],
    parameter_names: Optional[Sequence[str]] = None,
    starts: Optional[Sequence[Sequence[float]]] = None,
    bounds: Optional[Mapping[str, Sequence[float]]] = None,
) -> FitResult:
    """Подогнать выбранные параметры по точкам (vg_V, va_V, ia_A).

    Для каждого параметра необходимо явно задать конечные физические границы.
    Положительные параметры оптимизируются в логарифмической шкале.
    """
    try:
        from scipy.optimize import least_squares
    except ImportError as exc:
        raise RuntimeError("Для подгонки требуется пакет scipy") from exc

    if isinstance(dev_or_cfg, c.Device):
        base = dev_or_cfg.config()
    elif isinstance(dev_or_cfg, c.DeviceConfig):
        base = dev_or_cfg
    else:
        raise TypeError("Ожидается vactube.Device или vactube.DeviceConfig")
    base = _copy_device_config(base)
    data = _normalise_points(points)

    if isinstance(parameter_names, str):
        raise TypeError("parameter_names должен быть последовательностью имён")
    names = list(parameter_names) if parameter_names is not None else [
        "d_cathode_grid_m",
        "d_grid_anode_m",
        "contact_potential_V",
    ]
    if any(not isinstance(name, str) for name in names):
        raise TypeError("Имена параметров должны быть строками")
    unknown = [name for name in names if name not in _PARAMETER_NAMES]
    if unknown:
        raise ValueError(f"Неизвестные параметры подгонки: {', '.join(unknown)}")
    if not names:
        raise ValueError("Укажите хотя бы один параметр для подгонки")
    if len(set(names)) != len(names):
        raise ValueError("Параметры подгонки должны быть уникальными")

    lower, upper = _normalise_bounds(names, bounds)
    initial = np.array([_current_value(base, name) for name in names], dtype=float)
    if not np.isfinite(initial).all():
        raise ValueError("Начальные значения параметров должны быть конечными")
    if any(name in _POSITIVE_PARAMETERS for name in names) and any(
        initial[index] <= 0.0
        for index, name in enumerate(names)
        if name in _POSITIVE_PARAMETERS
    ):
        raise ValueError("Положительные параметры должны иметь положительные начальные значения")
    initial = np.clip(initial, lower, upper)

    max_current = max(abs(ia) for _, _, ia in data)
    if max_current == 0.0:
        raise ValueError("Нулевые токи не содержат информации для подгонки")
    epsilon = 0.01 * max_current

    log_lower = np.array([
        np.log(value) if name in _POSITIVE_PARAMETERS else value
        for name, value in zip(names, lower)
    ])
    log_upper = np.array([
        np.log(value) if name in _POSITIVE_PARAMETERS else value
        for name, value in zip(names, upper)
    ])
    positive = np.array([name in _POSITIVE_PARAMETERS for name in names])

    def decode(variables: np.ndarray) -> np.ndarray:
        values = np.asarray(variables, dtype=float).copy()
        values[positive] = np.exp(values[positive])
        return values

    def encode(values: np.ndarray) -> np.ndarray:
        variables = np.asarray(values, dtype=float).copy()
        if np.any(variables[positive] <= 0.0):
            raise ValueError("Положительные параметры должны иметь положительные старты")
        variables[positive] = np.log(variables[positive])
        return variables

    def residual(variables: np.ndarray) -> np.ndarray:
        x = decode(variables)
        cfg = _copy_device_config(base)
        for name, value in zip(names, x):
            _set_value(cfg, name, float(value))
        device = c.Device(cfg)
        values = []
        for vg, va, ia_data in data:
            op = device.op(G=vg, A=va, T=cfg.cathode_temperature_K)
            ia_model = float(device.evaluate(op).current("A"))
            sigma = max(abs(ia_data) + epsilon, epsilon)
            values.append((ia_model - ia_data) / sigma)
        residuals = np.asarray(values, dtype=float)
        if not np.isfinite(residuals).all():
            raise FloatingPointError("Модель вернула нечисловые невязки при подгонке")
        return residuals

    start_points = [initial]
    if starts is not None:
        for start in starts:
            values = np.asarray(start, dtype=float)
            if values.shape != (len(names),) or not np.isfinite(values).all():
                raise ValueError("Каждый старт должен содержать конечное значение для каждого параметра")
            start_points.append(values)

    best = None
    for start in start_points:
        start = encode(np.clip(start, lower, upper))
        result = least_squares(
            residual,
            start,
            bounds=(log_lower, log_upper),
            x_scale="jac",
            ftol=1e-12,
            xtol=1e-12,
            gtol=1e-12,
            max_nfev=5000,
        )
        if (
            best is None
            or (result.success and not best.success)
            or (result.success == best.success and result.cost < best.cost)
        ):
            best = result

    fitted_values = decode(best.x)
    optimization_jacobian = np.asarray(best.jac, dtype=float)
    correlation, rank = _correlation_from_jacobian(optimization_jacobian)
    residual_jacobian = optimization_jacobian.copy()
    for index, is_positive in enumerate(positive):
        if is_positive:
            residual_jacobian[:, index] /= fitted_values[index]
    warnings = []
    if rank < len(names):
        warnings.append(
            "Неидентифицируемые параметры: ранг матрицы Якоби ниже числа параметров"
        )
    if np.any(np.abs(correlation - np.eye(len(names))) > 0.995):
        warnings.append(
            "Сильная корреляция параметров; рекомендуется зафиксировать один параметр"
        )
    active_parameters = [
        name for name, active in zip(names, best.active_mask) if active != 0
    ]
    if active_parameters:
        warnings.append(
            "Параметры достигли заданных границ: " + ", ".join(active_parameters)
        )
    if not best.success:
        warnings.append("Оптимизатор остановился без выполнения критерия сходимости")

    values = dict(zip(names, (float(value) for value in fitted_values)))
    residual_values = residual(best.x)
    chi2 = float(np.mean(residual_values * residual_values))
    return FitResult(
        parameters=values,
        cost=float(best.cost),
        chi2_per_point=chi2,
        success=bool(best.success),
        message=str(best.message),
        correlation=correlation,
        warnings=warnings,
        residual_jacobian=residual_jacobian,
    )
