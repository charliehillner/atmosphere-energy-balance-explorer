import atmosphere.constants as constants
import numpy as np

from atmosphere.validation import validate_finite, validate_positive_finite

def linear_profile(intercept, slope):
    """
    Returns a function that computes a linear profile based on the given intercept and slope.
    
    Parameters:
    - intercept: The y-intercept of the linear profile.
    - slope: The slope of the linear profile.
    
    Returns:
    A function that takes a single argument (x) and returns the value of the linear profile at that point.
    """
    def profile(x):
        return intercept + slope * x
    return profile

def constant_profile(value):
    """
    Returns a function that computes a constant profile based on the given value.
    
    Parameters:
    - value: The constant value of the profile.
    
    Returns:
    A function that takes a single argument (x) and returns the constant value.
    """
    return linear_profile(value, 0)

def piecewise_linear_profile(breakpoints, values):
    """
    Returns a function that computes a piecewise linear profile based on the given breakpoints and values.
    
    Parameters:
    - breakpoints: A list of x-values where the slope changes.
    - values: A list of y-values corresponding to each breakpoint.
    
    Returns:
    A function that takes a single argument (x) and returns the value of the piecewise linear profile at that point.
    """
    breakpoints = np.asarray(breakpoints, dtype=float)
    values = np.asarray(values, dtype=float)
    
    if breakpoints.ndim != 1 or values.ndim != 1:
        raise ValueError("Breakpoints and values must be one-dimensional.")
    
    if not np.isfinite(breakpoints).all():
        raise ValueError("All breakpoints must be finite numbers.")
    
    if not np.isfinite(values).all():
        raise ValueError("All values must be finite numbers.")
    
    if len(breakpoints) < 2:
        raise ValueError("At least two breakpoints are required.")
    
    if len(breakpoints) != len(values):
        raise ValueError("Breakpoints and values must have the same length.")
    
    if not np.all(np.diff(breakpoints) > 0):
        raise ValueError("Breakpoints must be strictly increasing.")
    
    def profile(x):
        x = np.asarray(x, dtype=float)
        if not np.isfinite(x).all():
            raise ValueError("All x values must be finite numbers.")
        if np.any(x < breakpoints[0]):
            raise ValueError(f"x={x} is below the minimum breakpoint {breakpoints[0]}.")
        if np.any(x > breakpoints[-1]):
            raise ValueError(f"x={x} is above the maximum breakpoint {breakpoints[-1]}.")
        return np.interp(x, breakpoints, values)

    return profile

def two_layer_temperature_profile(
    surface_temperature,
    transition_altitude,
    max_altitude,
    lower_lapse_rate,
    upper_lapse_rate
):
    surface_temperature = validate_positive_finite(
        surface_temperature, "Surface temperature", scalar=True
    )
    transition_altitude = validate_positive_finite(
        transition_altitude, "Transition altitude", scalar=True
    )
    max_altitude = validate_positive_finite(
        max_altitude, "Maximum altitude", scalar=True
    )
    lower_lapse_rate = validate_finite(
        lower_lapse_rate, "Lower lapse rate", scalar=True
    )
    upper_lapse_rate = validate_finite(
        upper_lapse_rate, "Upper lapse rate", scalar=True
    )
    
    if transition_altitude >= max_altitude or transition_altitude <= 0:
        raise ValueError("Transition altitude must be between 0 and maximum altitude.")
    
    transition_temperature = (
        surface_temperature
        - lower_lapse_rate * transition_altitude
    )
    
    if transition_temperature <= 0:
        raise ValueError("Transition temperature must be positive.")

    top_temperature = (
        transition_temperature
        - upper_lapse_rate * (max_altitude - transition_altitude)
    )
    
    if top_temperature <= 0:
        raise ValueError("Top temperature must be positive.")

    return piecewise_linear_profile(
        [0.0, transition_altitude, max_altitude],
        [surface_temperature, transition_temperature, top_temperature]
    )

def two_layer_temperature_gradient_profile(
    transition_altitude,
    lower_lapse_rate,
    upper_lapse_rate
):
    transition_altitude = validate_positive_finite(
        transition_altitude, "Transition altitude", scalar=True
    )
    lower_lapse_rate = validate_finite(
        lower_lapse_rate, "Lower lapse rate", scalar=True
    )
    upper_lapse_rate = validate_finite(
        upper_lapse_rate, "Upper lapse rate", scalar=True
    )
    
    def profile(z):
        return np.where(
            np.asarray(z) < transition_altitude,
            -lower_lapse_rate,
            -upper_lapse_rate
        )

    return profile