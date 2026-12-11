"""Single-level exit problem (paper Section 4.1): band system (22), premium (23), inversion (24)."""

import numpy as np
from scipy.optimize import brentq

from src import config
from src.model import kappas, roots


def _consts(r: float = config.R, mu: float = config.MU, sigma2: float = config.SIGMA2):
    a1, a2 = roots(r, mu, sigma2)
    k1, k2 = kappas(a1, a2)
    return a1, a2, k1, k2


def chi(t, a1: float, a2: float, k1: float, k2: float):
    """chi(t) = kappa_1 t^alpha1 + kappa_2 t^alpha2 (chi(1) = chi'(1) = 1)."""
    return k1 * t**a1 + k2 * t**a2


def dchi(t, a1: float, a2: float, k1: float, k2: float):
    """chi'(t)."""
    return k1 * a1 * t ** (a1 - 1.0) + k2 * a2 * t ** (a2 - 1.0)


def v_kappa(m, a1: float, a2: float, k1: float, k2: float) -> np.ndarray:
    """Pair of the r-harmonic function with smooth fit at m: (k1 m^(1-a1), k2 m^(1-a2))."""
    return np.array([k1 * m ** (1.0 - a1), k2 * m ** (1.0 - a2)])


def dv_kappa(m, a1: float, a2: float, k1: float, k2: float) -> np.ndarray:
    """d v_kappa / dm."""
    return np.array([(1.0 - a1) * k1 * m ** (-a1), (1.0 - a2) * k2 * m ** (-a2)])


def G(z, m, a1: float, a2: float, k1: float, k2: float):
    """G_z(m) = m chi(z/m): value at z of the smooth-fit function at m."""
    return m * chi(z / m, a1, a2, k1, k2)


def D(z, m, a1: float, a2: float, k1: float, k2: float):
    """D_z(m) = z chi'(z/m): z times the derivative at z of the smooth-fit function at m."""
    return z * dchi(z / m, a1, a2, k1, k2)


def _a_of_b(z: float, b: float, c) -> float:
    """Root a in (0, z) of G_z(a) = G_z(b) (G_z strictly convex with minimum z at m = z)."""
    target = G(z, b, *c)
    lo = z * 0.5
    while G(z, lo, *c) <= target:
        lo *= 0.5
        if lo < 1e-300:
            raise RuntimeError("no lower bracket for a(b)")
    return brentq(lambda m: G(z, m, *c) - target, lo, z, xtol=1e-15, rtol=1e-14)


def solve_band(beta: float, z: float = 1.0, **par) -> tuple[float, float] | None:
    """Band (a, b) of system (22): G_z(a) = G_z(b), (1+beta) D_z(b) = (1-beta) D_z(a); None for beta < 0."""
    if not -1.0 < beta < 1.0:
        raise ValueError("beta must lie in (-1, 1)")
    if beta <= 0:
        return None
    c = _consts(**par)

    def phi_b(b: float) -> float:
        a = _a_of_b(z, b, c)
        return (1.0 + beta) * D(z, b, *c) - (1.0 - beta) * D(z, a, *c)

    lo = z * (1.0 + 1e-9)
    hi = z * 1.01
    while phi_b(hi) > 0:
        hi = z + (hi - z) * 2.0
        if hi > 1e6 * z:
            raise RuntimeError("no upper bracket for b")
    b = brentq(phi_b, lo, hi, xtol=1e-15, rtol=1e-14)
    return _a_of_b(z, b, c), b


def band_unit(beta: float) -> tuple[float, float]:
    """(a_hat(beta), b_hat(beta)): the band at level one; the band at level z is z times it (homogeneity)."""
    band = solve_band(beta, 1.0)
    if band is None:
        raise ValueError("a resistance has no band")
    return band


def premium_w(beta: float) -> float:
    """w(beta) = G_1(a_hat(beta)) - 1 (equation (23)): relative premium at the level."""
    a, _ = band_unit(beta)
    return float(G(1.0, a, *_consts()) - 1.0)


def invert_band(a: float, b: float) -> tuple[float, float]:
    """Inversion (24): (z, beta) from the band (a, b)."""
    a1, a2, k1, k2 = _consts()
    num = k1 * (b ** (1.0 - a1) - a ** (1.0 - a1))
    den = k2 * (a ** (1.0 - a2) - b ** (1.0 - a2))
    z = (num / den) ** (1.0 / (a2 - a1))
    da, db = D(z, a, a1, a2, k1, k2), D(z, b, a1, a2, k1, k2)
    return float(z), float((da - db) / (da + db))
