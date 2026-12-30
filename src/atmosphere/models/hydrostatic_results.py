from dataclasses import dataclass
from typing import Optional
import numpy as np
from atmosphere.models import hydrostatics
from atmosphere.validation import validate_positive_finite


@dataclass
class HydrostaticResult:
    altitude: np.ndarray
    temperature: np.ndarray
    pressure: np.ndarray
    density: np.ndarray

    pressure_gradient: np.ndarray
    pressure_scale_height: np.ndarray
    column_mass: np.ndarray

    half_pressure_height: float | None
    integrated_column_mass: float
    density_gradient: Optional[np.ndarray] = None


def build_hydrostatic_result(
    altitude,
    surface_pressure,
    temperature_profile,
    pressure_profile,
    *,
    temperature_gradient_profile=None
) -> HydrostaticResult:
    altitude = validate_positive_finite(
        altitude, "Altitude", allow_zero=True
    )
    if altitude.ndim != 1 or altitude.size < 2:
        raise ValueError("Altitude must be a one-dimensional array with at least two elements.")
    if altitude[0] != 0:
        raise ValueError("Altitude must start at zero.")
    if np.any(np.diff(altitude) <= 0):
        raise ValueError("Altitude must be strictly increasing.")
    
    
    temperature = temperature_profile(altitude)
    pressure = pressure_profile(altitude)
    density = hydrostatics.air_density(pressure, temperature)

    pressure_gradient = hydrostatics.pressure_gradient(density)
    pressure_scale_height = hydrostatics.pressure_scale_height(temperature)
    column_mass = hydrostatics.column_mass_from_pressure(surface_pressure, pressure)

    half_pressure_height = hydrostatics.half_pressure_height(
        pressure_profile, surface_pressure, np.max(altitude)
    )

    integrated_column_mass = hydrostatics.column_mass_from_density(
        altitude, density
    )
    
    density_gradient = None
    if temperature_gradient_profile is not None:
        temperature_gradient = temperature_gradient_profile(
            altitude
        )

        density_gradient = hydrostatics.density_gradient(
            density,
            temperature,
            temperature_gradient
        )

    return HydrostaticResult(
        altitude=altitude,
        temperature=temperature,
        pressure=pressure,
        density=density,
        pressure_gradient=pressure_gradient,
        pressure_scale_height=pressure_scale_height,
        column_mass=column_mass,
        half_pressure_height=half_pressure_height,
        integrated_column_mass=integrated_column_mass,
        density_gradient=density_gradient
    )