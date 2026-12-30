import numpy as np
import pytest

from atmosphere.constants import GRAVITY, R_D
from atmosphere.models.hydrostatics import (
    air_density,
    air_pressure,
    air_temperature,
    hydrostatic_pressure_ode,
    hydrostatic_pressure_quadrature,
    isothermal_pressure,
    linear_temperature_pressure,
    pressure_scale_height,
    isothermal_half_pressure_height,
    half_pressure_height,
    pressure_gradient,
    density_gradient,
    column_mass_from_pressure,
    column_mass_from_density,
)

from atmosphere.profiles import (
    constant_profile,
    linear_profile,
    piecewise_linear_profile,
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

# pressure scale height tests
def test_pressure_scale_height_reference():
    assert pressure_scale_height(288.15) == pytest.approx(
        8434.4, rel=1e-4
    )


def test_pressure_scale_height_temperature_dependence():
    assert pressure_scale_height(300) == pytest.approx(
        2 * pressure_scale_height(150)
    )


def test_pressure_at_scale_height():
    temperature = 288.15
    surface_pressure = 101325

    altitude = pressure_scale_height(temperature)

    pressure = isothermal_pressure(
        altitude, surface_pressure, temperature
    )

    assert pressure == pytest.approx(surface_pressure / np.e)


def test_pressure_scale_height_array():
    temperatures = np.array([250, 280, 300])

    np.testing.assert_allclose(
        pressure_scale_height(temperatures),
        [pressure_scale_height(t) for t in temperatures]
    )

# half pressure height tests
def test_isothermal_half_pressure_height():
    temperature = 288.15
    surface_pressure = 101325

    altitude = isothermal_half_pressure_height(temperature)

    pressure = isothermal_pressure(
        altitude, surface_pressure, temperature
    )

    assert pressure == pytest.approx(surface_pressure / 2)


def test_numerical_half_pressure_height():
    temperature = 288.15
    surface_pressure = 101325

    def profile(z):
        return isothermal_pressure(
            z, surface_pressure, temperature
        )

    actual = half_pressure_height(
        profile, surface_pressure, 10000
    )

    expected = isothermal_half_pressure_height(temperature)

    assert actual == pytest.approx(expected, rel=1e-8)


def test_half_pressure_height_not_reached():
    def profile(z):
        return isothermal_pressure(z, 101325, 288.15)

    assert half_pressure_height(
        profile, 101325, 1000
    ) is None


def test_linear_half_pressure_height():
    surface_pressure = 101325
    surface_temperature = 288.15
    lapse_rate = 0.0065

    def profile(z):
        return linear_temperature_pressure(
            z,
            surface_pressure,
            surface_temperature,
            lapse_rate
        )

    altitude = half_pressure_height(
        profile, surface_pressure, 10000
    )

    assert altitude is not None
    assert profile(altitude) == pytest.approx(
        surface_pressure / 2
    )
    
    # pressure gradient tests
    
def test_pressure_gradient_reference():
    density = 1.225

    assert pressure_gradient(density) == pytest.approx(
        -density * GRAVITY
    )


def test_pressure_gradient_always_negative():
    density = np.array([1.225, 1.0, 0.5, 0.1])

    assert np.all(pressure_gradient(density) < 0)


def test_pressure_gradient_finite_difference():
    altitude = 5000
    temperature = 288.15
    surface_pressure = 101325
    dz = 1.0

    pressure = isothermal_pressure(
        altitude, surface_pressure, temperature
    )

    density = air_density(pressure, temperature)

    numerical_gradient = (
        isothermal_pressure(
            altitude + dz, surface_pressure, temperature
        )
        - isothermal_pressure(
            altitude - dz, surface_pressure, temperature
        )
    ) / (2 * dz)

    assert pressure_gradient(density) == pytest.approx(
        numerical_gradient, rel=1e-7
    )
    
    # density gradient tests
    
@pytest.mark.parametrize(
    "lapse_rate, expected_sign",
    [
        (0.0065, -1),
        (0.0, -1),
        (-0.0065, -1),
        (0.04, 1),
    ]
)
def test_density_gradient_sign(lapse_rate, expected_sign):
    gradient = density_gradient(
        density=1.225,
        temperature=288.15,
        temperature_gradient=-lapse_rate
    )

    assert np.sign(gradient) == expected_sign


def test_density_gradient_critical_lapse_rate():
    critical_lapse_rate = GRAVITY / R_D

    gradient = density_gradient(
        density=1.225,
        temperature=288.15,
        temperature_gradient=-critical_lapse_rate
    )

    assert gradient == pytest.approx(0, abs=1e-15)


def test_density_gradient_finite_difference():
    surface_pressure = 101325
    surface_temperature = 288.15
    lapse_rate = 0.0065

    altitude = 5000
    dz = 1.0

    def rho(z):
        temperature = surface_temperature - lapse_rate * z

        pressure = linear_temperature_pressure(
            z,
            surface_pressure,
            surface_temperature,
            lapse_rate
        )

        return air_density(pressure, temperature)

    numerical_gradient = (
        rho(altitude + dz) - rho(altitude - dz)
    ) / (2 * dz)

    analytical_gradient = density_gradient(
        rho(altitude),
        surface_temperature - lapse_rate * altitude,
        -lapse_rate
    )

    assert analytical_gradient == pytest.approx(
        numerical_gradient, rel=1e-7, abs=0
    )
    
    # atmospheric column mass tests
    
def test_column_mass_at_surface():
    assert column_mass_from_pressure(
        101325, 101325
    ) == pytest.approx(0)


def test_column_mass_monotonicity():
    pressure = np.array([101325, 90000, 80000, 70000])

    mass = column_mass_from_pressure(101325, pressure)

    assert mass[0] == pytest.approx(0)
    assert np.all(np.diff(mass) > 0)


def test_column_mass_constant_density():
    altitude = np.linspace(0, 1000, 101)
    density = np.full_like(altitude, 1.2)

    mass = column_mass_from_density(altitude, density)

    assert mass == pytest.approx(1200)


def test_column_mass_linear_density():
    altitude = np.linspace(0, 1000, 101)
    density = 1.2 - 0.0004 * altitude

    mass = column_mass_from_density(altitude, density)

    assert mass == pytest.approx(1000)
    
    # hydrostatic pressure solvers comparison tests
    
@pytest.mark.parametrize("lapse_rate", [0.0, 0.0065, -0.003])
def test_hydrostatic_column_mass_consistency(lapse_rate):
    altitude = np.linspace(0, 10000, 1001)

    surface_pressure = 101325
    surface_temperature = 288.15

    profile = linear_profile(
        surface_temperature, -lapse_rate
    )

    temperature = profile(altitude)

    pressure = hydrostatic_pressure_ode(
        altitude, surface_pressure, profile
    )

    density = air_density(pressure, temperature)

    mass_from_density = column_mass_from_density(
        altitude, density
    )

    mass_from_pressure = column_mass_from_pressure(
        surface_pressure, pressure[-1]
    )

    assert mass_from_density == pytest.approx(
        mass_from_pressure, rel=1e-7
    )


def test_piecewise_hydrostatic_column_mass_consistency():
    altitude = np.linspace(0, 10000, 1001)

    profile = piecewise_linear_profile(
        [0, 1000, 2000, 10000],
        [288.15, 281.65, 285, 233]
    )

    pressure = hydrostatic_pressure_ode(
        altitude, 101325, profile
    )

    density = air_density(
        pressure, profile(altitude)
    )

    mass_from_density = column_mass_from_density(
        altitude, density
    )

    mass_from_pressure = column_mass_from_pressure(
        101325, pressure[-1]
    )

    assert mass_from_density == pytest.approx(
        mass_from_pressure, rel=2e-6
    )
    
def test_column_mass_integration_convergence():
    surface_pressure = 101325
    temperature = 288.15
    max_altitude = 10000

    reference_mass = column_mass_from_pressure(
        surface_pressure,
        isothermal_pressure(
            max_altitude, surface_pressure, temperature
        )
    )

    def integration_error(n_points):
        altitude = np.linspace(
            0, max_altitude, n_points
        )

        pressure = isothermal_pressure(
            altitude, surface_pressure, temperature
        )

        density = air_density(pressure, temperature)

        mass = column_mass_from_density(
            altitude, density
        )

        return abs(mass - reference_mass)

    coarse_error = integration_error(5)
    fine_error = integration_error(41)

    assert fine_error < coarse_error

# input validation tests for pressure scale height, half pressure height, pressure gradient, density gradient, and column mass functions
def test_column_mass_invalid_pressure():
    with pytest.raises(ValueError):
        column_mass_from_pressure(101325, 110000)


@pytest.mark.parametrize(
    "altitude, density",
    [
        ([1000, 2000], [1.2, 1.0]),
        ([0, 2000, 1000], [1.2, 1.1, 1.0]),
        ([0, 1000, 1000], [1.2, 1.1, 1.0]),
        ([0, 1000], [1.2]),
        ([0], [1.2]),
        ([0, 1000], [1.2, 0]),
        ([0, 1000], [1.2, -1]),
        ([0, 1000], [1.2, np.nan]),
        ([[0, 1000]], [[1.2, 1.0]]),
    ]
)
def test_invalid_column_mass_parameters(altitude, density):
    with pytest.raises(ValueError):
        column_mass_from_density(altitude, density)