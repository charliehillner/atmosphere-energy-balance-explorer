import numpy as np
import pytest

from atmosphere.constants import GRAVITY, R_D
from atmosphere.profiles import constant_profile
from atmosphere.models.hydrostatics import isothermal_pressure
from atmosphere.models.hydrostatic_results import (
    HydrostaticResult,
    build_hydrostatic_result,
)


def test_build_isothermal_result():
    altitude = np.linspace(0, 10000, 101)
    p0 = 101325
    t0 = 288.15

    result = build_hydrostatic_result(
        altitude,
        p0,
        constant_profile(t0),
        lambda z: isothermal_pressure(z, p0, t0),
        temperature_gradient_profile=constant_profile(0)
    )

    assert isinstance(result, HydrostaticResult)

    # Check profile dimensions
    profiles = [
        result.altitude,
        result.temperature,
        result.pressure,
        result.density,
        result.pressure_gradient,
        result.pressure_scale_height,
        result.column_mass,
        result.density_gradient,
    ]

    for profile in profiles:
        assert profile.shape == altitude.shape
        assert np.all(np.isfinite(profile))

    # Check physical properties
    assert result.pressure[0] == pytest.approx(p0)
    assert np.all(np.diff(result.pressure) < 0)
    assert np.all(np.diff(result.density) < 0)
    assert np.all(result.density_gradient < 0)

    # Check half-pressure height
    expected_half_height = R_D * t0 / GRAVITY * np.log(2)

    assert result.half_pressure_height == pytest.approx(
        expected_half_height
    )

    # Check column mass consistency
    assert result.integrated_column_mass == pytest.approx(
        result.column_mass[-1],
        rel=1e-7
    )

def test_build_result_without_temperature_gradient():
    altitude = np.linspace(0, 10000, 101)

    result = build_hydrostatic_result(
        altitude,
        101325,
        constant_profile(288.15),
        lambda z: isothermal_pressure(z, 101325, 288.15)
    )

    assert result.density_gradient is None

def test_build_result_half_pressure_not_reached():
    altitude = np.linspace(0, 1000, 101)

    result = build_hydrostatic_result(
        altitude,
        101325,
        constant_profile(288.15),
        lambda z: isothermal_pressure(z, 101325, 288.15)
    )

    assert result.half_pressure_height is None

@pytest.mark.parametrize(
    "altitude",
    [
        [],
        [0],
        [1000, 2000],
        [0, 2000, 1000],
        [0, 1000, 1000],
        [0, np.nan],
        [[0, 1000]],
    ]
)
def test_build_result_invalid_altitude(altitude):
    with pytest.raises(ValueError):
        build_hydrostatic_result(
            altitude,
            101325,
            constant_profile(288.15),
            lambda z: isothermal_pressure(z, 101325, 288.15)
        )