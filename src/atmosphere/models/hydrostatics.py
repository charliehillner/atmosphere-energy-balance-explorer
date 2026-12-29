import numpy as np
import atmosphere.constants as constants
from atmosphere.validation import (
    validate_finite,
    validate_positive_finite,
)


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