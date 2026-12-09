"""Загрузка конфигов ламп из YAML в DeviceConfig. Ядро C++ YAML не знает."""
from pathlib import Path

import yaml

from . import _core as c

_ROLES = {
    "cathode": c.Role.Cathode, "heater": c.Role.Heater, "grid": c.Role.Grid,
    "screen": c.Role.Screen, "suppressor": c.Role.Suppressor, "anode": c.Role.Anode,
}


def _material(spec, materials_dir: Path) -> "c.Material":
    """spec: имя файла в configs/materials ИЛИ словарь с полями."""
    if isinstance(spec, str):
        spec = yaml.safe_load((materials_dir / f"{spec}.yaml").read_text(encoding="utf-8"))
    m = c.Material()
    for k, v in (spec or {}).items():
        setattr(m, k, v)
    return m


def load_tube(path, materials_dir=None) -> "c.DeviceConfig":
    path = Path(path)
    materials_dir = Path(materials_dir) if materials_dir else path.parent.parent / "materials"
    d = yaml.safe_load(path.read_text(encoding="utf-8"))

    cfg = c.DeviceConfig()
    cfg.name = d["name"]
    cfg.cathode_temperature_K = float(d.get("cathode_temperature_K", 1050.0))
    cfg.modules = list(d["modules"])
    cfg.params = {k: float(v) for k, v in (d.get("params") or {}).items()}

    g = d["geometry"]
    cfg.geometry.cathode_area_m2 = float(g["cathode_area_m2"])
    cfg.geometry.d_cathode_grid_m = float(g.get("d_cathode_grid_m", 0.0))
    cfg.geometry.d_grid_anode_m = float(g.get("d_grid_anode_m", 0.0))
    if "grid" in g:
        cfg.geometry.grid.pitch_m = float(g["grid"]["pitch_m"])
        cfg.geometry.grid.wire_radius_m = float(g["grid"]["wire_radius_m"])

    if "planes" in g:
        planes = []
        for plane in g["planes"]:
            item = c.ElectrodePlane()
            item.electrode = plane["electrode"]
            item.x_m = float(plane["x_m"])
            if "grid" in plane:
                item.grid.pitch_m = float(plane["grid"]["pitch_m"])
                item.grid.wire_radius_m = float(plane["grid"]["wire_radius_m"])
            planes.append(item)
        cfg.geometry.planes = planes
        if planes:
            by_name = {item.electrode: item.x_m for item in planes}
            cathode_x = min((item.x_m for item in planes if item.electrode.startswith("K")), default=0.0)
            grid_x = by_name.get("G", next((item.x_m for item in planes if item.electrode.lower().startswith("g")), cathode_x))
            anode_x = by_name.get("A", next((item.x_m for item in planes if item.electrode.lower().startswith("a")), grid_x))
            cfg.geometry.d_cathode_grid_m = max(0.0, grid_x - cathode_x)
            cfg.geometry.d_grid_anode_m = max(0.0, anode_x - grid_x)

    els = []
    for e in d["electrodes"]:
        el = c.Electrode()
        el.name = e["name"]
        el.role = _ROLES[e["role"]]
        el.material = _material(e.get("material"), materials_dir)
        els.append(el)
    cfg.electrodes = els
    return cfg
