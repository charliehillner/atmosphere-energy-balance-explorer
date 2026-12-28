import numpy as np
import pytest

from atmosphere.profiles import (
    constant_profile,
    linear_profile,
    piecewise_linear_profile,
)


# Constant profile

def test_constant_profile_scalar():
    profile = constant_profile(288.15)
    assert profile(1000) == pytest.approx(288.15)


def test_constant_profile_array():
    profile = constant_profile(288.15)
    x = np.array([0, 1000, 2000])

    np.testing.assert_allclose(
        profile(x),
        [288.15, 288.15, 288.15]
    )


# Linear profile

def test_linear_profile_scalar():
    profile = linear_profile(288.15, -0.0065)

    assert profile(0) == pytest.approx(288.15)
    assert profile(1000) == pytest.approx(281.65)


def test_linear_profile_array():
    profile = linear_profile(288.15, -0.0065)
    x = np.array([0, 1000, 2000])

    np.testing.assert_allclose(
        profile(x),
        [288.15, 281.65, 275.15]
    )


def test_linear_profile_with_zero_slope():
    x = np.linspace(0, 10000, 101)

    np.testing.assert_allclose(
        linear_profile(288.15, 0)(x),
        constant_profile(288.15)(x)
    )


# Piecewise linear profile

def test_piecewise_linear_at_breakpoints():
    breakpoints = [0, 1000, 2000]
    values = [290, 280, 285]

    profile = piecewise_linear_profile(breakpoints, values)

    np.testing.assert_allclose(
        profile(np.array(breakpoints)),
        values
    )


def test_piecewise_linear_interpolation():
    profile = piecewise_linear_profile(
        [0, 1000, 2000],
        [290, 280, 285]
    )

    assert profile(500) == pytest.approx(285)
    assert profile(1500) == pytest.approx(282.5)


def test_piecewise_linear_array():
    profile = piecewise_linear_profile(
        [0, 1000, 2000],
        [290, 280, 285]
    )

    np.testing.assert_allclose(
        profile(np.array([0, 500, 1000, 1500, 2000])),
        [290, 285, 280, 282.5, 285]
    )


# Input validation

@pytest.mark.parametrize(
    "breakpoints, values",
    [
        ([0], [290]),
        ([0, 1000], [290]),
        ([1000, 0], [290, 280]),
        ([0, 1000, 1000], [290, 280, 275]),
        ([0, np.inf], [290, 280]),
        ([0, np.nan], [290, 280]),
        ([0, 1000], [290, np.nan]),
        ([0, 1000], [290, np.inf]),
        ([[0, 1000]], [[290, 280]]),
    ]
)
def test_invalid_profile_parameters(breakpoints, values):
    with pytest.raises(ValueError):
        piecewise_linear_profile(breakpoints, values)


@pytest.mark.parametrize(
    "x",
    [
        -1,
        2001,
        np.nan,
        np.inf,
        -np.inf,
        np.array([500, 2500]),
        np.array([-100, 500]),
        np.array([500, np.nan]),
    ]
)
def test_invalid_evaluation_points(x):
    profile = piecewise_linear_profile(
        [0, 1000, 2000],
        [290, 280, 285]
    )

    with pytest.raises(ValueError):
        profile(x)