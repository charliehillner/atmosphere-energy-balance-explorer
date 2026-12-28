import atmosphere.constants as constants
import numpy as np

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