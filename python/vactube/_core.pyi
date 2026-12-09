"""Stub-файл типов для nanobind-модуля vactube._core (написан вручную, см. этап A7)."""
from enum import Enum
from typing import Any, Dict, List, overload


class Role(Enum):
    Cathode: Any
    Heater: Any
    Grid: Any
    Screen: Any
    Suppressor: Any
    Anode: Any


class GeometryType(Enum):
    Planar: Any
    Cylindrical: Any


class Material:
    name: str
    work_function_eV: float
    richardson_lambda: float
    secondary_yield_max: float
    secondary_e_max_eV: float
    thermal_conductivity: float

    def __init__(self) -> None: ...


class GridGeometry:
    pitch_m: float
    wire_radius_m: float

    def __init__(self) -> None: ...


class ElectrodePlane:
    electrode: str
    x_m: float
    grid: GridGeometry

    def __init__(self) -> None: ...


class Geometry:
    type: GeometryType
    cathode_area_m2: float
    d_cathode_grid_m: float
    d_grid_anode_m: float
    grid: GridGeometry
    planes: List[ElectrodePlane]

    def __init__(self) -> None: ...


class Electrode:
    name: str
    role: Role
    material: Material

    def __init__(self) -> None: ...


class DeviceConfig:
    name: str
    geometry: Geometry
    electrodes: List[Electrode]
    modules: List[str]
    cathode_temperature_K: float
    params: Dict[str, float]

    def __init__(self) -> None: ...

    def validate(self) -> None: ...


class OperatingPoint:
    v: List[float]
    cathode_temperature_K: float
    heater_power_W: float
    age_s: float

    def __init__(self) -> None: ...


class Result:
    i: List[float]
    electrode_names: List[str]
    c: List[List[float]]
    diagnostics: Dict[str, float]

    def current(self, name: str) -> float: ...

    @overload
    def __getitem__(self, idx: int) -> float: ...

    @overload
    def __getitem__(self, name: str) -> float: ...


class Device:
    def __init__(self, cfg: DeviceConfig) -> None: ...

    def evaluate(self, op: OperatingPoint) -> Result: ...

    def jacobian(self, op: OperatingPoint, step_V: float = 1e-4) -> List[List[float]]: ...

    def electrode_index(self, name: str) -> int: ...

    def electrode_index(self, role: Role) -> int: ...

    def make_op(self, voltages: Dict[str, float]) -> OperatingPoint: ...

    def op(self, **kwargs: float) -> OperatingPoint: ...

    def capacitance_matrix(self, op: OperatingPoint) -> List[List[float]]: ...

    def current(self, res: Result, name: str) -> float: ...

    def config(self) -> DeviceConfig: ...


def available_modules() -> List[str]: ...

def amplification_factor_planar(geometry: Geometry) -> float: ...
