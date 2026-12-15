import numpy as np
import pytest

from lamberthub import battin1984, izzo2015
from lamberthub.p_solvers.battin import _xi_at_x


def test_exceeded_maximum_number_of_iterations():
    # Initial conditions
    mu_earth = 3.986004418e5  # [km ** 3 / s ** 2]
    r1 = np.array([1.0, 0.0, 0.0])  # [km]
    r2 = np.array([0.0, 1.0, 0.0])  # [km]
    tof = 1000  # [s]

    # Solving the problem with only two iteration so an error is raised
    with pytest.raises(ValueError) as excinfo:
        v1, v2 = battin1984(
            mu_earth, r1, r2, tof, maxiter=1, is_prograde=True, is_low_path=True
        )
    assert "Exceeded maximum number of iterations!" in excinfo.exconly()


def test_xi_matches_continued_fraction():
    """The series for xi must agree with equation (53), evaluated backwards."""
    for x in [0.1, 1.0, 5.0]:
        eta = x / (np.sqrt(1 + x) + 1) ** 2
        tail = 1.0
        for n in range(200, 3, -1):
            tail = 1 + n**2 / (4 * n**2 - 1) * eta / tail
        expected = 8 * (np.sqrt(1 + x) + 1) / (3 + 1 / (5 + eta + 9 * eta / 7 / tail))
        assert np.isclose(_xi_at_x(x), expected, rtol=1e-13)


def test_velocities_match_known_orbit():
    """Transfer between two points of an orbit with a = 12000 km and e = 0.5."""
    mu_earth = 398600.4418  # [km ** 3 / s ** 2]
    r1 = np.array([-13706.838284965, 7965.769437854, 0.0])  # [km]
    r2 = np.array([-16206.153135617, -5465.878577982, 0.0])  # [km]
    tof = 4317.146529745407  # [s]

    v1, v2 = battin1984(mu_earth, r1, r2, tof, atol=1e-13, rtol=1e-13)
    expected_v1, expected_v2 = izzo2015(mu_earth, r1, r2, tof)

    assert np.allclose(v1, expected_v1, rtol=1e-9, atol=1e-9)
    assert np.allclose(v2, expected_v2, rtol=1e-9, atol=1e-9)
