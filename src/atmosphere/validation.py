import numpy as np


def validate_finite(value, name, *, scalar=False):
    """
    Validate that a numeric value or array contains only
    finite values.

    If scalar=True, only scalar inputs are accepted.
    """
    if value is None:
        raise ValueError(f"{name} must not be None.")

    value = np.asarray(value, dtype=float)

    if scalar and value.ndim != 0:
        raise ValueError(f"{name} must be a scalar.")

    if not np.all(np.isfinite(value)):
        raise ValueError(f"{name} must contain only finite values.")

    return float(value) if scalar else value


def validate_positive_finite(
    value,
    name,
    *,
    scalar=False,
    allow_zero=False
):
    """
    Validate that a numeric value or array contains only
    finite, positive values.

    If allow_zero=True, non-negative values are accepted.
    """
    value = validate_finite(value, name, scalar=scalar)

    if allow_zero:
        if np.any(value < 0):
            raise ValueError(f"{name} must be non-negative.")
    else:
        if np.any(value <= 0):
            raise ValueError(f"{name} must be strictly positive.")

    return value