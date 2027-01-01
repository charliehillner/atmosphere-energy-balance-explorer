import numpy as np
import pytest

from atmosphere.profiles import (
    constant_profile,
    linear_profile,
    piecewise_linear_profile,
    two_layer_temperature_gradient_profile,
    two_layer_temperature_profile,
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
        

# tests for two_layer_temperature_profile and two_layer_temperature_gradient_profile

TWO_LAYER_PARAMS = {
    "surface_temperature": 288.15,
    "transition_altitude": 5000.0,
    "max_altitude": 10000.0,
    "lower_lapse_rate": 0.0065,
    "upper_lapse_rate": -0.001,
}

# temperature profile tests

@pytest.mark.parametrize(
    "altitude, expected",
    [
        (0.0, 288.15),
        (2500.0, 271.90),
        (5000.0, 255.65),
        (7500.0, 258.15),
        (10000.0, 260.65),
    ]
)
def test_two_layer_temperature_profile_scalar(
    altitude, expected
):
    profile = two_layer_temperature_profile(
        **TWO_LAYER_PARAMS
    )

    assert profile(altitude) == pytest.approx(expected)

def test_two_layer_temperature_profile_array():
    profile = two_layer_temperature_profile(
        **TWO_LAYER_PARAMS
    )

    altitude = np.array([
        0, 2500, 5000, 7500, 10000
    ])

    expected = np.array([
        288.15, 271.90, 255.65, 258.15, 260.65
    ])

    np.testing.assert_allclose(
        profile(altitude),
        expected,
        rtol=1e-12,
        atol=1e-12
    )

def test_two_layer_temperature_profile_continuity():
    profile = two_layer_temperature_profile(
        **TWO_LAYER_PARAMS
    )

    transition = TWO_LAYER_PARAMS["transition_altitude"]
    epsilon = 1e-6

    left = profile(transition - epsilon)
    center = profile(transition)
    right = profile(transition + epsilon)

    assert left == pytest.approx(center, abs=1e-8, rel=0)
    assert right == pytest.approx(center, abs=1e-8, rel=0)

def test_two_layer_temperature_profile_isothermal():
    params = {
        **TWO_LAYER_PARAMS,
        "lower_lapse_rate": 0.0,
        "upper_lapse_rate": 0.0,
    }

    profile = two_layer_temperature_profile(**params)

    altitude = np.linspace(0, 10000, 101)

    np.testing.assert_allclose(
        profile(altitude),
        np.full_like(altitude, 288.15)
    )

def test_two_layer_temperature_profile_equal_lapse_rates():
    params = {
        **TWO_LAYER_PARAMS,
        "lower_lapse_rate": 0.0065,
        "upper_lapse_rate": 0.0065,
    }

    profile = two_layer_temperature_profile(**params)

    altitude = np.linspace(0, 10000, 101)

    expected = 288.15 - 0.0065 * altitude

    np.testing.assert_allclose(
        profile(altitude),
        expected,
        rtol=1e-12,
        atol=1e-12
    )

# temperature gradient profile tests

@pytest.mark.parametrize(
    "altitude, expected",
    [
        (0.0, -0.0065),
        (2500.0, -0.0065),
        (4999.0, -0.0065),
        (5000.0, 0.001),
        (5001.0, 0.001),
        (10000.0, 0.001),
    ]
)
def test_two_layer_temperature_gradient_scalar(
    altitude, expected
):
    gradient = two_layer_temperature_gradient_profile(
        5000.0,
        0.0065,
        -0.001
    )

    assert gradient(altitude) == pytest.approx(expected)

def test_two_layer_temperature_gradient_array():
    gradient = two_layer_temperature_gradient_profile(
        5000.0,
        0.0065,
        -0.001
    )

    altitude = np.array([
        0, 2500, 4999, 5000, 7500, 10000
    ])

    expected = np.array([
        -0.0065,
        -0.0065,
        -0.0065,
        0.001,
        0.001,
        0.001
    ])

    np.testing.assert_allclose(
        gradient(altitude),
        expected
    )

@pytest.mark.parametrize(
    "altitude",
    [1000.0, 2500.0, 7500.0, 9000.0]
)
def test_two_layer_temperature_gradient_consistency(
    altitude
):
    profile = two_layer_temperature_profile(
        **TWO_LAYER_PARAMS
    )

    gradient = two_layer_temperature_gradient_profile(
        5000.0,
        0.0065,
        -0.001
    )

    h = 0.1

    numerical_gradient = (
        profile(altitude + h)
        - profile(altitude - h)
    ) / (2 * h)

    assert gradient(altitude) == pytest.approx(
        numerical_gradient,
        rel=1e-7,
        abs=1e-10
    )

# validation tests for two_layer_temperature_profile and two_layer_temperature_gradient_profile

@pytest.mark.parametrize(
    "overrides",
    [
        {"transition_altitude": -1000.0},
        {"transition_altitude": 0.0},
        {"transition_altitude": 10000.0},
        {"transition_altitude": 11000.0},
        {"max_altitude": 0.0},
        {"max_altitude": -1000.0},
        {"surface_temperature": 0.0},
        {"surface_temperature": -100.0},
        {"surface_temperature": np.nan},
        {"transition_altitude": np.inf},
        {"max_altitude": np.inf},
        {"lower_lapse_rate": np.nan},
        {"upper_lapse_rate": np.inf},
    ]
)
def test_two_layer_temperature_profile_invalid_parameters(
    overrides
):
    params = {
        **TWO_LAYER_PARAMS,
        **overrides
    }

    with pytest.raises(ValueError):
        two_layer_temperature_profile(**params)
        

@pytest.mark.parametrize(
    "overrides",
    [
        # Negative temperature at the transition.
        {"lower_lapse_rate": 0.1},

        # Negative temperature at the top.
        {"upper_lapse_rate": 0.1},

        # Exactly zero temperature at the top.
        {
            "surface_temperature": 300.0,
            "lower_lapse_rate": 0.02,
            "upper_lapse_rate": 0.04,
        },

        # Negative transition temperature despite
        # a positive top temperature.
        {
            "lower_lapse_rate": 0.1,
            "upper_lapse_rate": -0.1,
        },
    ]
)
def test_two_layer_temperature_profile_nonpositive_temperature(
    overrides
):
    params = {
        **TWO_LAYER_PARAMS,
        **overrides
    }

    with pytest.raises(ValueError):
        two_layer_temperature_profile(**params)


@pytest.mark.parametrize(
    "transition, lower, upper",
    [
        (0.0, 0.0065, 0.0),
        (-1000.0, 0.0065, 0.0),
        (np.inf, 0.0065, 0.0),
        (5000.0, np.nan, 0.0),
        (5000.0, 0.0065, np.inf),
    ]
)
def test_two_layer_temperature_gradient_invalid_parameters(
    transition, lower, upper
):
    with pytest.raises(ValueError):
        two_layer_temperature_gradient_profile(
            transition,
            lower,
            upper
        )
