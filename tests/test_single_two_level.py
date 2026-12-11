"""Unit tests of the single-level band system (22), inversion (24) and two-level regimes (Section 4)."""

import numpy as np
import pytest

from src.single_level import G, D, _consts, band_unit, invert_band, premium_w, solve_band
from src.two_level import critical_separation, solve_27, solve_support_above, solve_support_below


@pytest.mark.parametrize("beta,band", [(0.05, (0.975163, 1.025150)), (0.30, (0.856907, 1.154180)),
                                      (0.60, (0.731329, 1.311287)), (0.90, (0.625261, 1.465402))])
def test_table1_bands(beta, band):
    a, b = solve_band(beta)
    assert a == pytest.approx(band[0], abs=6e-7) and b == pytest.approx(band[1], abs=6e-7)


def test_band_system_residuals_and_homogeneity():
    c = _consts()
    a, b = solve_band(0.4, 1.0)
    assert G(1.0, a, *c) == pytest.approx(G(1.0, b, *c), rel=1e-12)
    assert 1.4 * D(1.0, b, *c) == pytest.approx(0.6 * D(1.0, a, *c), rel=1e-10)
    a3, b3 = solve_band(0.4, 3.7)
    assert (a3, b3) == pytest.approx((3.7 * a, 3.7 * b), rel=1e-10)


def test_resistance_has_no_band():
    assert solve_band(-0.3) is None


def test_inversion_round_trip():
    z, beta = invert_band(0.856907, 1.154180)
    assert z == pytest.approx(1.0, abs=1e-5) and beta == pytest.approx(0.3, abs=1e-5)
    for beta in (0.05, 0.3, 0.6, 0.9):
        a, b = solve_band(beta, 1.7)
        z, bb = invert_band(a, b)
        assert z == pytest.approx(1.7, rel=1e-8) and bb == pytest.approx(beta, abs=1e-8)


def test_premium_strictly_increasing_with_paper_endpoints():
    w = np.array([premium_w(round(0.05 * k, 2)) for k in range(1, 20)])
    assert np.all(np.diff(w) > 0)
    assert w[0] == pytest.approx(6.3e-4, rel=0.02) and w[-1] == pytest.approx(0.202, abs=5e-4)


def test_table2_corner_candidates():
    for H, a_H, V, bstar in ((1.30, 0.640912, 0.739447, -0.1498), (1.15, 0.700309, 0.436581, -0.3922), (1.10, 0.740293, 0.320458, -0.5146)):
        sol = solve_support_below(0.9, 1.0, H, -0.9)
        assert sol.regime == "C"
        assert sol.corner.m == pytest.approx(a_H, abs=1e-6)
        assert sol.corner.slope == pytest.approx(V, abs=1e-6)
        assert sol.corner.beta_star == pytest.approx(bstar, abs=1e-4)


def test_support_below_regimes():
    assert solve_support_below(0.9, 1.0, 1.6, -0.3).regime == "A"
    b = solve_support_below(0.9, 1.0, 1.15, -0.2)
    assert b.regime == "B" and b.band == pytest.approx((0.6683, 1.3422), abs=1e-4) and b.residual < 1e-9
    c = solve_support_below(0.9, 1.0, 1.15, -0.5)
    assert c.regime == "C" and c.band == pytest.approx((0.7003, 1.15), abs=1e-4)


def test_support_above_stop_loss_threshold():
    s = solve_support_above(-0.9, 1.0, 1.2, 0.9)
    assert s.regime == "C'"
    assert s.corner.m == pytest.approx(1.748663, abs=1e-6)
    assert s.corner.slope == pytest.approx(1.907686, abs=1e-6)
    assert s.corner.beta_star == pytest.approx(-0.31217, abs=1e-5)
    assert solve_support_above(-0.2, 1.0, 1.2, 0.9).regime == "B'"


def test_critical_separation_and_merged_root():
    assert critical_separation(0.6, 0.6) == pytest.approx(1.79301900, abs=1e-7)
    assert critical_separation(0.9, 0.9) == pytest.approx(2.344, abs=5e-4)
    from src.two_level import consts
    root = solve_27(1.0, 0.6, 1.5, 0.6, (0.64, 2.0))
    assert root[0] == pytest.approx(0.642802, abs=1e-5) and root[1] == pytest.approx(2.009030, abs=1e-5)
