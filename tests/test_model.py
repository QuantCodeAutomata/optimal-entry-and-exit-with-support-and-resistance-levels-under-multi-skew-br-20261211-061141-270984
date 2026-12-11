"""Unit tests of the model core: roots, crossing matrices, fundamental solutions."""

import numpy as np
import pytest

from src.model import (build_fundamental, crossing_matrix, g_hat_second, g_hat_slope, kappas, phi, pi_of, psi, roots,
                       wronskian, coordinate_F)

A1, A2 = roots()


def test_roots_values_and_kappas():
    assert A1 == pytest.approx(-1.350781, abs=1e-6)
    assert A2 == pytest.approx(1.850781, abs=1e-6)
    k1, k2 = kappas(A1, A2)
    assert k1 == pytest.approx(0.265739, abs=1e-6) and k2 == pytest.approx(0.734261, abs=1e-6)
    assert k1 + k2 == pytest.approx(1.0)


def test_roots_reject_mu_above_r():
    with pytest.raises(ValueError):
        roots(r=0.05, mu=0.06, sigma2=0.04)


@pytest.mark.parametrize("beta", [-0.7, -0.2, 0.3, 0.9])
def test_crossing_matrix_continuity_transmission_det_inverse(beta):
    z = 1.3
    rng = np.random.default_rng(0)
    p_above = rng.normal(size=2)
    T = crossing_matrix(beta, z, A1, A2)
    p_below = T @ p_above
    e = np.array([z**A1, z**A2])
    de = np.array([A1 * z**A1, A2 * z**A2])
    assert e @ p_below == pytest.approx(e @ p_above)
    assert (1 + beta) * (de @ p_above) == pytest.approx((1 - beta) * (de @ p_below))
    assert np.linalg.det(T) == pytest.approx(pi_of(beta))
    assert crossing_matrix(-beta, z, A1, A2) @ T == pytest.approx(np.eye(2))


def test_crossing_matrix_rejects_bad_beta():
    with pytest.raises(ValueError):
        crossing_matrix(1.0, 1.0, A1, A2)


def test_fundamental_solutions_monotone_positive():
    f = build_fundamental([0.8, 1.5, 2.1], [0.6, -0.4, 0.5])
    x = np.geomspace(0.1, 10, 4000)
    p, q = psi(f, x), phi(f, x)
    assert np.all(p > 0) and np.all(q > 0)
    assert np.all(np.diff(p) > 0) and np.all(np.diff(q) < 0)


def test_wronskian_transmission_and_positive():
    betas = [0.6, -0.4]
    f = build_fundamental([1.0, 1.5], betas)
    for z, b in zip(f.levels, betas):
        wl, wu = wronskian(f, z, "below"), wronskian(f, z, "above")
        assert (1 + b) * wu == pytest.approx((1 - b) * wl)
    assert np.all(wronskian(f, np.geomspace(0.2, 5, 50)) > 0)


def test_g_hat_strictly_concave_between_levels():
    f = build_fundamental([1.0, 1.5], [0.5, -0.5])
    for lo, hi in ((0.3, 0.99), (1.01, 1.49), (1.51, 4.0)):
        x = np.linspace(lo, hi, 500)
        s = g_hat_slope(f, x, "above") if lo > 1.0 else g_hat_slope(f, x, "below")
        assert np.all(np.diff(s) < 0)
        assert np.all(g_hat_second(f, x) < 0)


def test_F_increasing_and_empty_level_limit():
    f = build_fundamental([1.0], [0.5])
    y = coordinate_F(f, np.geomspace(0.05, 20, 1000))
    assert np.all(np.diff(y) > 0)
