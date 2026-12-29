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