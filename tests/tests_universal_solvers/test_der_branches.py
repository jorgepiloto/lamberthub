"""Multi-revolution cases with two roots on the same side of x = 0."""

import numpy as np
from numpy.testing import assert_allclose
import pytest

from lamberthub import der2011
from lamberthub.universal_solvers import der

MU = 398600.4418


def test_circular_one_revolution():
    """Recover a circular orbit after 1.33 periods (issue #209)."""
    radius = 12000.0
    angle = 0.33 * 2 * np.pi
    r1 = radius * np.array([1.0, 0.0, 0.0])
    r2 = radius * np.array([np.cos(angle), np.sin(angle), 0.0])
    omega = np.sqrt(MU / radius**3)
    tof = 1.33 * 2 * np.pi / omega

    v1, v2 = der2011(MU, r1, r2, tof, M=1, atol=1e-12, rtol=1e-12)

    for r, v in ((r1, v1), (r2, v2)):
        assert_allclose(v, omega * np.array([-r[1], r[0], 0.0]), atol=1e-10, rtol=0)


@pytest.mark.parametrize(
    ("low", "expected1", "expected2"),
    [
        (
            True,
            [-2.94200758331762, 3.41566302529223, 0.0],
            [4.50763570225248, -0.05816268929207, 0.0],
        ),
        (
            False,
            [-2.68118453819957, 3.56572780070105, 0.0],
            [4.45493816783971, 0.23809913334116, 0.0],
        ),
    ],
)
def test_long_way_two_revolutions(low, expected1, expected2):
    """Check both branches using independent semilatus rectum solutions."""
    angle = np.deg2rad(310.0)
    r1 = np.array([12000.0, 0.0, 0.0])
    r2 = 12000.0 * np.array([np.cos(angle), np.sin(angle), 0.0])

    v1, v2 = der2011(
        MU, r1, r2, 19924.21605606362, M=2, is_low_path=low, atol=1e-12, rtol=1e-12
    )
    assert_allclose(v1, expected1, atol=1e-10, rtol=0)
    assert_allclose(v2, expected2, atol=1e-10, rtol=0)


@pytest.mark.parametrize("low", [True, False])
def test_long_way_below_minimum(low):
    """Reject flight times just below the 19904.3117443193 s minimum."""
    angle = np.deg2rad(310.0)
    r1 = np.array([12000.0, 0.0, 0.0])
    r2 = 12000.0 * np.array([np.cos(angle), np.sin(angle), 0.0])

    with pytest.raises(ValueError, match="No feasible solution"):
        der2011(MU, r1, r2, 19904.311724414987, M=2, is_low_path=low)


@pytest.mark.parametrize(("sigma", "M"), [(-0.95, 1), (0.95, 5)])
def test_minimum_newton_fallback(monkeypatch, sigma, M):
    """Check the Newton fallback independently of the primary Brent search."""
    expected = der._compute_minimum_time(sigma, M, 35, 1e-12, 1e-12)

    def fail_brent(*args, **kwargs):
        raise ValueError("force Newton search")

    monkeypatch.setattr(der, "brentq", fail_brent)
    result = der._compute_minimum_time(sigma, M, 35, 1e-12, 1e-12)
    assert_allclose(result, expected, atol=1e-12, rtol=0)
