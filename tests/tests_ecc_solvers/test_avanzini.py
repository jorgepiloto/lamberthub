import numpy as np
from numpy.testing import assert_allclose
import pytest

from lamberthub import avanzini2008, izzo2015


def test_transfer_angle_is_zero_raises_exception():
    with pytest.raises(ValueError) as excinfo:
        r1, r2 = [i * np.ones(3) for i in range(1, 3)]
        avanzini2008(1.00, r1, r2, 1.00)
    assert "Transfer angle was found to be zero!" in excinfo.exconly()


def test_multi_revolution_not_possible():
    with pytest.raises(ValueError) as excinfo:
        r1, r2 = [i * np.ones(3) for i in range(1, 3)]
        avanzini2008(1.00, r1, r2, 1.00, M=2)
    assert (
        "Avanzini is not able to work within the multi-revolution scenario!"
        in excinfo.exconly()
    )


@pytest.mark.parametrize("is_prograde", [True, False])
def test_equatorial_transfer(is_prograde):
    # Regression test for issue #208
    mu_earth = 398600.4418  # [km ** 3 / s ** 2]
    r1 = np.array([-8053.56576297, 10370.906729752, 0.0])  # [km]
    r2 = np.array([-11658.216064506, -7480.241833712, 0.0])  # [km]
    tof = 4317.146529745407  # [s]

    v1, v2 = avanzini2008(mu_earth, r1, r2, tof, is_prograde=is_prograde)
    expected_v1, expected_v2 = izzo2015(mu_earth, r1, r2, tof, is_prograde=is_prograde)

    assert_allclose(v1, expected_v1, rtol=1e-6, atol=1e-6)
    assert_allclose(v2, expected_v2, rtol=1e-6, atol=1e-6)
