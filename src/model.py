"""Geometric multi-skew Brownian motion: roots, crossing matrices, fundamental solutions.

Paper Section 2: on a level-free stretch an r-harmonic function is
u(x) = A x^alpha1 + B x^alpha2 with pair p = (A, B); crossing a level z with
coefficient beta maps pairs by p_below = T_beta(z) p_above (Lemma 2.7).
"""

from typing import NamedTuple

import numpy as np

from src import config


class Fundamental(NamedTuple):
    """Fundamental solutions psi_r, phi_r of a multi-skew model (Definition 2.9)."""

    levels: np.ndarray  # sorted levels z_1 < ... < z_n
    betas: np.ndarray  # skew coefficients beta_i in (-1, 1)
    alpha1: float  # negative root
    alpha2: float  # root larger than one
    psi_pairs: np.ndarray  # (n+1, 2) pairs of psi_r on the n+1 stretches
    phi_pairs: np.ndarray  # (n+1, 2) pairs of phi_r on the n+1 stretches


def roots(r: float = config.R, mu: float = config.MU, sigma2: float = config.SIGMA2) -> tuple[float, float]:
    """Roots alpha1 < 0 < 1 < alpha2 of 0.5 sigma^2 a (a-1) + mu a - r = 0."""
    if sigma2 <= 0 or r <= 0 or mu >= r:
        raise ValueError("need sigma2 > 0, r > 0 and mu < r")
    m = mu - sigma2 / 2.0
    disc = np.sqrt(m * m + 2.0 * sigma2 * r)
    return float((-m - disc) / sigma2), float((-m + disc) / sigma2)


def kappas(alpha1: float, alpha2: float) -> tuple[float, float]:
    """kappa_1 = (alpha2-1)/(alpha2-alpha1), kappa_2 = (1-alpha1)/(alpha2-alpha1)."""
    d = alpha2 - alpha1
    return (alpha2 - 1.0) / d, (1.0 - alpha1) / d


def crossing_matrix(beta: float, z: float, alpha1: float, alpha2: float) -> np.ndarray:
    """T_beta(z) with p_below = T_beta(z) p_above (Lemma 2.7)."""
    if not -1.0 < beta < 1.0:
        raise ValueError("beta must lie in (-1, 1)")
    d = alpha2 - alpha1
    return np.array(
        [
            [d - (alpha1 + alpha2) * beta, -2.0 * alpha2 * beta * z**d],
            [2.0 * alpha1 * beta * z**-d, (1.0 + beta) * alpha2 - (1.0 - beta) * alpha1],
        ]
    ) / (d * (1.0 - beta))


def build_fundamental(
    levels, betas, r: float = config.R, mu: float = config.MU, sigma2: float = config.SIGMA2
) -> Fundamental:
    """Pairs of psi_r (continued upward by T_{-beta}) and phi_r (continued downward by T_{+beta})."""
    levels = np.asarray(levels, dtype=float)
    betas = np.asarray(betas, dtype=float)
    if levels.shape != betas.shape or levels.ndim != 1 or len(levels) < 1:
        raise ValueError("levels and betas must be 1-d arrays of equal positive length")
    if np.any(levels <= 0) or np.any(np.diff(levels) <= 0):
        raise ValueError("levels must be positive and strictly increasing")
    a1, a2 = roots(r, mu, sigma2)
    n = len(levels)
    psi = np.zeros((n + 1, 2))
    phi = np.zeros((n + 1, 2))
    psi[0] = (0.0, 1.0)
    for i in range(n):
        psi[i + 1] = crossing_matrix(-betas[i], levels[i], a1, a2) @ psi[i]
    phi[n] = (1.0, 0.0)
    for i in range(n - 1, -1, -1):
        phi[i] = crossing_matrix(betas[i], levels[i], a1, a2) @ phi[i + 1]
    return Fundamental(levels, betas, a1, a2, psi, phi)


def stretch_index(levels: np.ndarray, x, side: str = "below") -> np.ndarray:
    """Stretch index of x; a point at a level is assigned to the stretch below or above it."""
    if side not in ("below", "above"):
        raise ValueError("side must be 'below' or 'above'")
    return np.searchsorted(levels, x, side="left" if side == "below" else "right")


def pair_value(pairs: np.ndarray, idx, x, alpha1: float, alpha2: float) -> np.ndarray:
    """e_x p = A x^alpha1 + B x^alpha2 for the pair of the stretch idx."""
    p = pairs[idx]
    return p[..., 0] * x**alpha1 + p[..., 1] * x**alpha2


def pair_xderiv(pairs: np.ndarray, idx, x, alpha1: float, alpha2: float) -> np.ndarray:
    """e'_x p = x u'(x) for the pair of the stretch idx."""
    p = pairs[idx]
    return alpha1 * p[..., 0] * x**alpha1 + alpha2 * p[..., 1] * x**alpha2


def psi(f: Fundamental, x, side: str = "below") -> np.ndarray:
    """psi_r(x)."""
    x = np.asarray(x, dtype=float)
    return pair_value(f.psi_pairs, stretch_index(f.levels, x, side), x, f.alpha1, f.alpha2)


def phi(f: Fundamental, x, side: str = "below") -> np.ndarray:
    """phi_r(x)."""
    x = np.asarray(x, dtype=float)
    return pair_value(f.phi_pairs, stretch_index(f.levels, x, side), x, f.alpha1, f.alpha2)


def dpsi(f: Fundamental, x, side: str = "below") -> np.ndarray:
    """psi_r'(x) (one-sided at a level)."""
    x = np.asarray(x, dtype=float)
    return pair_xderiv(f.psi_pairs, stretch_index(f.levels, x, side), x, f.alpha1, f.alpha2) / x


def dphi(f: Fundamental, x, side: str = "below") -> np.ndarray:
    """phi_r'(x) (one-sided at a level)."""
    x = np.asarray(x, dtype=float)
    return pair_xderiv(f.phi_pairs, stretch_index(f.levels, x, side), x, f.alpha1, f.alpha2) / x


def wronskian(f: Fundamental, x, side: str = "below") -> np.ndarray:
    """W(x) = psi' phi - psi phi' = (alpha2-alpha1)(A_phi B_psi - B_phi A_psi) x^(alpha1+alpha2-1)."""
    x = np.asarray(x, dtype=float)
    idx = stretch_index(f.levels, x, side)
    pp, pf = f.psi_pairs[idx], f.phi_pairs[idx]
    cross = pf[..., 0] * pp[..., 1] - pf[..., 1] * pp[..., 0]
    return (f.alpha2 - f.alpha1) * cross * x ** (f.alpha1 + f.alpha2 - 1.0)


def coordinate_F(f: Fundamental, x) -> np.ndarray:
    """Concave coordinate F(x) = psi_r(x) / phi_r(x)."""
    return psi(f, x) / phi(f, x)


def g_hat_value(f: Fundamental, x) -> np.ndarray:
    """g_hat at y = F(x) for g(x) = x: x / phi_r(x)."""
    x = np.asarray(x, dtype=float)
    return x / phi(f, x)


def g_hat_slope(f: Fundamental, x, side: str = "below") -> np.ndarray:
    """Slope (17): g_hat'(y) = Phi(x)/W(x), Phi = phi_r - x phi_r' (one-sided at a level)."""
    x = np.asarray(x, dtype=float)
    return (phi(f, x, side) - x * dphi(f, x, side)) / wronskian(f, x, side)


def g_hat_second(f: Fundamental, x, r: float = config.R, mu: float = config.MU, sigma2: float = config.SIGMA2):
    """Second derivative (15): (2/(sigma^2 x^2)) (phi^3/W^2) (mu - r) x."""
    x = np.asarray(x, dtype=float)
    return 2.0 / (sigma2 * x**2) * phi(f, x) ** 3 / wronskian(f, x) ** 2 * (mu - r) * x


def pi_of(beta):
    """pi(beta) = (1 + beta) / (1 - beta) = det T_beta."""
    return (1.0 + beta) / (1.0 - beta)


def invert_F(f: Fundamental, y, x_lo: float = 1e-8, x_hi: float = 1e8, iters: int = 200) -> np.ndarray:
    """F^{-1}(y) by vectorised bisection in log x (F is continuous and strictly increasing)."""
    y = np.atleast_1d(np.asarray(y, dtype=float))
    lo = np.full(y.shape, np.log(x_lo))
    hi = np.full(y.shape, np.log(x_hi))
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        below = coordinate_F(f, np.exp(mid)) < y
        lo = np.where(below, mid, lo)
        hi = np.where(below, hi, mid)
    return np.exp(0.5 * (lo + hi))
