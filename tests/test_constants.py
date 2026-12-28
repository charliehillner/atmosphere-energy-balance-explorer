import pytest
import atmosphere.constants as constants

def test_positivity_of_constants():
    assert constants.GRAVITY > 0
    assert constants.PLANCK_CONSTANT > 0
    assert constants.SPEED_OF_LIGHT > 0
    assert constants.BOLTZMANN_CONSTANT > 0
    assert constants.STEFAN_BOLTZMANN_CONSTANT > 0
    assert constants.WIENS_DISPLACEMENT_CONSTANT > 0
    assert constants.R_D > 0
    assert constants.R_V > 0
    
def test_known_values():
    assert constants.SPEED_OF_LIGHT == 299_792_458.0
    assert constants.GRAVITY == pytest.approx(9.80665, rel=1e-9)
    assert constants.PLANCK_CONSTANT == pytest.approx(6.62607015e-34, rel=1e-8)