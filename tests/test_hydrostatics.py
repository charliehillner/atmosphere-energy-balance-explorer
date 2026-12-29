import numpy as np
import pytest

from atmosphere.constants import GRAVITY, R_D
from atmosphere.models.hydrostatics import (
    air_density,
    air_pressure,
    air_temperature,
    isothermal_pressure,
    linear_temperature_pressure,
)

from atmosphere.profiles import (
    constant_profile,
    linear_profile,
    piecewise_linear_profile,
)

from atmosphere.models.hydrostatics import (
    hydrostatic_pressure_quadrature,
    hydrostatic_pressure_ode,
)

# Equations of state

def test_air_density_reference_value():
    density = air_density(101325, 288.15)
    assert density == pytest.approx(1.225, rel=1e-4)


def test_ideal_gas_law_roundtrip():
    pressure = 101325
    temperature = 288.15

    density = air_density(pressure, temperature)

    assert air_pressure(density, temperature) == pytest.approx(pressure)
    assert air_temperature(pressure, density) == pytest.approx(temperature)


def test_air_density_broadcasting():
    pressure = np.array([101325, 90000, 80000])
    temperature = 288.15

    density = air_density(pressure, temperature)

    np.testing.assert_allclose(
        density,
        [air_density(p, temperature) for p in pressure]
    )


def test_density_decreases_with_temperature():
    assert air_density(101325, 300) < air_density(101325, 280)


# Isothermal atmosphere

def test_isothermal_surface_pressure():
    assert isothermal_pressure(0, 101325, 288.15) == pytest.approx(101325)


def test_isothermal_pressure_monotonicity():
    altitude = np.linspace(0, 10000, 101)
    pressure = isothermal_pressure(altitude, 101325, 288.15)

    assert np.all(pressure > 0)
    assert np.all(np.diff(pressure) < 0)


def test_isothermal_pressure_at_scale_height():
    temperature = 288.15
    surface_pressure = 101325
    scale_height = R_D * temperature / GRAVITY

    pressure = isothermal_pressure(
        scale_height, surface_pressure, temperature
    )

    assert pressure == pytest.approx(surface_pressure / np.e)


def test_isothermal_half_pressure():
    temperature = 288.15
    surface_pressure = 101325
    half_pressure_height = R_D * temperature / GRAVITY * np.log(2)

    pressure = isothermal_pressure(
        half_pressure_height, surface_pressure, temperature
    )

    assert pressure == pytest.approx(surface_pressure / 2)


def test_warmer_atmosphere_has_higher_pressure():
    cold = isothermal_pressure(5000, 101325, 270)
    warm = isothermal_pressure(5000, 101325, 300)

    assert warm > cold

# Linear temperature profile

def test_linear_surface_pressure():
    pressure = linear_temperature_pressure(
        0, 101325, 288.15, 0.0065
    )

    assert pressure == pytest.approx(101325)


@pytest.mark.parametrize("lapse_rate", [0.0065, 0, -0.003])
def test_linear_pressure_monotonicity(lapse_rate):
    altitude = np.linspace(0, 10000, 101)

    pressure = linear_temperature_pressure(
        altitude, 101325, 288.15, lapse_rate
    )

    assert np.all(pressure > 0)
    assert np.all(np.diff(pressure) < 0)


def test_zero_lapse_rate():
    altitude = np.linspace(0, 10000, 101)

    np.testing.assert_allclose(
        linear_temperature_pressure(altitude, 101325, 288.15, 0),
        isothermal_pressure(altitude, 101325, 288.15)
    )


def test_near_zero_lapse_rate():
    altitude = np.linspace(0, 10000, 101)

    np.testing.assert_allclose(
        linear_temperature_pressure(altitude, 101325, 288.15, 1e-12),
        isothermal_pressure(altitude, 101325, 288.15),
        rtol=1e-9,
        atol=0
    )


def test_linear_pressure_reference_value():
    pressure = linear_temperature_pressure(
        5000, 101325, 288.15, 0.0065
    )

    assert pressure == pytest.approx(54020, rel=1e-4)


def test_pressure_profiles_ordering():
    altitude = 5000

    cooling = linear_temperature_pressure(
        altitude, 101325, 288.15, 0.0065
    )

    isothermal = isothermal_pressure(
        altitude, 101325, 288.15
    )

    warming = linear_temperature_pressure(
        altitude, 101325, 288.15, -0.0065
    )

    assert cooling < isothermal < warming

# Validation tests

@pytest.mark.parametrize(
    "pressure, temperature",
    [
        (0, 288.15),
        (-1, 288.15),
        (101325, 0),
        (101325, -10),
        (np.nan, 288.15),
        (101325, np.inf),
    ]
)
def test_invalid_air_density_parameters(pressure, temperature):
    with pytest.raises(ValueError):
        air_density(pressure, temperature)


def test_invalid_altitude():
    with pytest.raises(ValueError):
        isothermal_pressure(-100, 101325, 288.15)


def test_nonpositive_temperature_at_altitude():
    with pytest.raises(ValueError):
        linear_temperature_pressure(
            20000, 101325, 288.15, 0.02
        )


def test_model_parameter_must_be_scalar():
    with pytest.raises(ValueError):
        isothermal_pressure(
            5000, [101325, 100000], 288.15
        )
        
NUMERICAL_SOLVERS = [
    hydrostatic_pressure_quadrature,
    hydrostatic_pressure_ode,
]

# Comparison of numerical solvers with analytical solutions

@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
def test_numerical_isothermal_pressure(solver):
    altitude = np.linspace(0, 10000, 101)
    surface_pressure = 101325
    temperature = 288.15

    expected = isothermal_pressure(
        altitude, surface_pressure, temperature
    )

    actual = solver(
        altitude,
        surface_pressure,
        constant_profile(temperature)
    )

    np.testing.assert_allclose(
        actual, expected, rtol=1e-7, atol=0
    )
    
@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
@pytest.mark.parametrize("lapse_rate", [0.0065, 0, -0.003])
def test_numerical_linear_pressure(solver, lapse_rate):
    altitude = np.linspace(0, 10000, 101)
    surface_pressure = 101325
    surface_temperature = 288.15

    profile = linear_profile(
        surface_temperature, -lapse_rate
    )

    expected = linear_temperature_pressure(
        altitude,
        surface_pressure,
        surface_temperature,
        lapse_rate
    )

    actual = solver(
        altitude, surface_pressure, profile
    )

    np.testing.assert_allclose(
        actual, expected, rtol=1e-7, atol=0
    )
    
def test_piecewise_linear_solvers_agree():
    altitude = np.linspace(0, 10000, 101)

    profile = piecewise_linear_profile(
        [0, 1000, 2000, 10000],
        [288.15, 281.65, 285, 233]
    )

    pressure_quadrature = hydrostatic_pressure_quadrature(
        altitude, 101325, profile
    )

    pressure_ode = hydrostatic_pressure_ode(
        altitude, 101325, profile
    )

    np.testing.assert_allclose(
        pressure_quadrature,
        pressure_ode,
        rtol=2e-6,
        atol=0
    )
    
@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
def test_piecewise_linear_analytical_reference(solver):
    breakpoints = np.array([0, 1000, 2000, 10000])
    temperatures = np.array([288.15, 281.65, 285, 233])

    profile = piecewise_linear_profile(
        breakpoints, temperatures
    )

    expected = [101325.0]

    for i in range(len(breakpoints) - 1):
        dz = breakpoints[i + 1] - breakpoints[i]

        lapse_rate = (
            temperatures[i] - temperatures[i + 1]
        ) / dz

        pressure = linear_temperature_pressure(
            dz,
            expected[-1],
            temperatures[i],
            lapse_rate
        )

        expected.append(pressure)

    actual = solver(
        breakpoints, 101325, profile
    )

    np.testing.assert_allclose(
        actual, expected, rtol=2e-6, atol=0
    )
    
    # General physical properties
    
@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
def test_numerical_surface_pressure(solver):
    pressure = solver(
        0, 101325, constant_profile(288.15)
    )

    assert pressure == pytest.approx(101325)


@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
def test_numerical_pressure_monotonicity(solver):
    altitude = np.linspace(0, 10000, 101)

    profile = piecewise_linear_profile(
        [0, 1000, 2000, 10000],
        [288.15, 281.65, 285, 233]
    )

    pressure = solver(altitude, 101325, profile)

    assert np.all(pressure > 0)
    assert np.all(np.diff(pressure) < 0)


@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
def test_numerical_scalar_array_consistency(solver):
    profile = constant_profile(288.15)

    scalar_result = solver(5000, 101325, profile)

    array_result = solver(
        np.array([5000]), 101325, profile
    )

    assert array_result.shape == (1,)
    assert scalar_result == pytest.approx(
        array_result[0], rel=1e-7
    )
    
# Input validation

@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
@pytest.mark.parametrize("temperature", [0, -10, np.nan, np.inf])
def test_invalid_temperature_profile(solver, temperature):
    with pytest.raises(ValueError):
        solver(
            5000,
            101325,
            constant_profile(temperature)
        )


@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
def test_invalid_temperature_inside_interval(solver):

    def profile(z):
        if 0 < z < 1000:
            return -10
        return 288.15

    with pytest.raises(ValueError):
        solver(1000, 101325, profile)


@pytest.mark.parametrize("solver", NUMERICAL_SOLVERS)
@pytest.mark.parametrize(
    "altitude",
    [
        -100,
        [1000, 500],
        [0, 1000, 1000],
        [],
        [[0, 1000]],
    ]
)
def test_invalid_numerical_altitude(solver, altitude):
    with pytest.raises(ValueError):
        solver(
            altitude,
            101325,
            constant_profile(288.15)
        )