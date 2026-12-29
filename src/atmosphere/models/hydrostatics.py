import numpy as np
import atmosphere.constants as constants
from atmosphere.validation import (
    validate_finite,
    validate_positive_finite,
)
from scipy.integrate import quad
from scipy.integrate import solve_ivp


def air_density(pressure, temperature):
    pressure = validate_positive_finite(pressure, "Pressure", scalar=False)
    temperature = validate_positive_finite(temperature, "Temperature", scalar=False)
    return pressure / (constants.R_D * temperature)

def air_pressure(density, temperature):
    density = validate_positive_finite(density, "Density", scalar=False)
    temperature = validate_positive_finite(temperature, "Temperature", scalar=False)
    return density * constants.R_D * temperature

def air_temperature(pressure, density):
    pressure = validate_positive_finite(pressure, "Pressure", scalar=False)
    density = validate_positive_finite(density, "Density", scalar=False)
    return pressure / (density * constants.R_D)

def isothermal_pressure(altitude, surface_pressure, temperature):
    altitude = validate_positive_finite(altitude, "Altitude", allow_zero=True)
    surface_pressure = validate_positive_finite(surface_pressure, "Surface pressure", scalar=True)
    temperature = validate_positive_finite(temperature, "Temperature", scalar=True)

    exponent = -constants.GRAVITY * altitude / (constants.R_D * temperature)

    return surface_pressure * np.exp(exponent)

def linear_temperature_pressure(
    altitude,
    surface_pressure,
    surface_temperature,
    lapse_rate
):
    altitude = validate_positive_finite(altitude, "Altitude", allow_zero=True)
    surface_pressure = validate_positive_finite(surface_pressure, "Surface pressure", scalar=True)
    surface_temperature = validate_positive_finite(surface_temperature, "Surface temperature", scalar=True)
    lapse_rate = validate_finite(lapse_rate, "Lapse rate", scalar=True)
    
    if lapse_rate == 0:
        return isothermal_pressure(altitude, surface_pressure, surface_temperature)
    
    # Calculate temperature at altitude
    temperature_at_altitude = surface_temperature - lapse_rate * altitude
    
    if np.any(temperature_at_altitude <= 0):
        raise ValueError("Temperature must be positive at all altitudes.")

    # Calculate pressure at altitude using the barometric formula for a linear temperature profile
    exponent = constants.GRAVITY / (constants.R_D * lapse_rate) * np.log1p(-lapse_rate * altitude / surface_temperature)
    return surface_pressure * np.exp(exponent)

def hydrostatic_pressure_quadrature(
    altitude,
    surface_pressure,
    temperature_profile
):
    altitude = validate_positive_finite(
        altitude, "Altitude", allow_zero=True
    )

    surface_pressure = validate_positive_finite(
        surface_pressure, "Surface pressure", scalar=True
    )

    if not callable(temperature_profile):
        raise ValueError("Temperature profile must be callable.")

    def integrand(z):
        temperature = validate_positive_finite(
            temperature_profile(z),
            "Temperature",
            scalar=True
        )
        return 1 / temperature

    def pressure_at_height(z):
        # Validate temperatures at both integration boundaries.
        integrand(0)
        integrand(z)

        integral, estimated_error = quad(integrand, 0, z)

        return surface_pressure * np.exp(
            -constants.GRAVITY / constants.R_D * integral
        )

    if altitude.ndim == 0:
        return pressure_at_height(float(altitude))

    if altitude.ndim != 1 or altitude.size == 0:
        raise ValueError("Altitude must be a non-empty 1D array.")

    if np.any(np.diff(altitude) <= 0):
        raise ValueError("Altitudes must be strictly increasing.")

    return np.array([
        pressure_at_height(z) for z in altitude
    ])
    
def hydrostatic_pressure_ode(
    altitude,
    surface_pressure,
    temperature_profile
):
    altitude = validate_positive_finite(
        altitude, "Altitude", allow_zero=True
    )

    surface_pressure = validate_positive_finite(
        surface_pressure, "Surface pressure", scalar=True
    )

    if not callable(temperature_profile):
        raise ValueError("Temperature profile must be callable.")

    def dp_dz(z, p):
        temperature = validate_positive_finite(
            temperature_profile(z),
            "Temperature",
            scalar=True
        )
        return -constants.GRAVITY / (constants.R_D * temperature) * p
    
    scalar_input = altitude.ndim == 0
    altitude = np.atleast_1d(altitude)

    if altitude.ndim != 1 or altitude.size == 0:
        raise ValueError("Altitude must be a non-empty 1D array.")

    if np.any(np.diff(altitude) <= 0):
        raise ValueError("Altitudes must be strictly increasing.")

    if altitude[-1] == 0:
        dp_dz(0, surface_pressure)
        pressure = np.array([surface_pressure])
    else:
        sol = solve_ivp(
            fun=dp_dz,
            t_span=(0, altitude[-1]),
            y0=[surface_pressure],
            t_eval=altitude,
            rtol=1e-10,
            atol=1e-6
        )

        if not sol.success:
            raise RuntimeError(
                f"Hydrostatic solver failed: {sol.message}"
            )

        pressure = validate_positive_finite(
            sol.y[0], "Computed pressure"
        )

    return float(pressure[0]) if scalar_input else pressure