"""vactube: физическая модель электронных ламп."""
from ._core import (  
    Device, DeviceConfig, Electrode, Geometry, GeometryType, GridGeometry,
    Material, OperatingPoint, Result, Role, available_modules,
    amplification_factor_planar,
)
from .io import load_tube  
from . import circuits  
from .fitting import FitResult, fit_parameters  
from .spice_export import spice_subckt, spice_subckt_from_tube  

__version__ = "1.0.0"
