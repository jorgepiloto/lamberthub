"""Tests for Negrete's contour integral Lambert solver."""

import numpy as np
from numpy.testing import assert_allclose
import pytest
from scipy.integrate import solve_ivp

from lamberthub import negrete2024

MU = 1.0


def _propagate(r, v, tof):
    """Propagate the state with a tight numerical integration of its motion."""
    solution = solve_ivp(
        lambda _, s: np.concatenate([s[3:], -MU * s[:3] / np.linalg.norm(s[:3]) ** 3]),
        (0.0, tof),
        np.concatenate([r, v]),
        method="DOP853",
        rtol=1e-12,
        atol=1e-12,
    )
    return solution.y[:3, -1], solution.y[3:, -1]


@pytest.mark.parametrize("speed", [1.5, 1.8, 2.5])
@pytest.mark.parametrize("flight_path_angle", [-0.5, 0.0, 0.5])
@pytest.mark.parametrize("tof", [0.2, 1.0, 5.0])
def test_hyperbolic_transfer(speed, flight_path_angle, tof):
    """Recover the velocities of a known hyperbolic orbit."""
    r1 = np.array([1.0, 0.0, 0.0])
    v1 = speed * np.array([np.sin(flight_path_angle), np.cos(flight_path_angle), 0.0])
    r2, v2 = _propagate(r1, v1, tof)

    found_v1, found_v2 = negrete2024(MU, r1, r2, tof)

    assert_allclose(found_v1, v1, atol=1e-6)
    assert_allclose(found_v2, v2, atol=1e-6)
