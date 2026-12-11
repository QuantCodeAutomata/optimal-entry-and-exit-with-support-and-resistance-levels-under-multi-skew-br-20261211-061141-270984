"""Two-level exit problems (paper Sections 4.2-4.3): corner candidates, system (27), thresholds, H_c."""

from typing import NamedTuple

import numpy as np
from scipy.optimize import brentq, root

from src import config
from src.model import crossing_matrix, pi_of, roots, kappas
from src.single_level import band_unit, dv_kappa, solve_band, v_kappa


def consts(r: float = config.R, mu: float = config.MU, sigma2: float = config.SIGMA2):
    """(alpha1, alpha2, kappa1, kappa2)."""
    a1, a2 = roots(r, mu, sigma2)
    k1, k2 = kappas(a1, a2)
    return a1, a2, k1, k2


def eval_pair(pair: np.ndarray, x: float, c) -> tuple[float, float]:
    """Value u(x) = e_x p and derivative u'(x) = e'_x p / x for a pair p."""
    a1, a2 = c[0], c[1]
    val = pair[0] * x**a1 + pair[1] * x**a2
    der = (a1 * pair[0] * x**a1 + a2 * pair[1] * x**a2) / x
    return float(val), float(der)


def tangent_above_support(m: float, L: float, beta_L: float, c) -> np.ndarray:
    """Pair on (L, inf) of the r-harmonic function with smooth fit at m < L, support/resistance at L."""
    return crossing_matrix(-beta_L, L, c[0], c[1]) @ v_kappa(m, *c)


def tangent_below_level(m: float, H: float, beta_H: float, c) -> np.ndarray:
    """Pair on (0, H) of the r-harmonic function with smooth fit at m > H, level H with beta_H."""
    return crossing_matrix(beta_H, H, c[0], c[1]) @ v_kappa(m, *c)


class Corner(NamedTuple):
    """Corner candidate at a resistance (paper Lemma 4.4)."""

    m: float  # a_H (support below) or b_L (support above)
    slope: float  # arrival slope V'_H in (0,1) or V'_L > 1
    beta_star: float  # threshold beta*_H or beta*_L
    band_single: tuple  # the single-skew band of the support: (a_1, b_1) or (a_2, b_2)


def corner_support_below(beta_L: float, L: float, H: float, c=None) -> Corner | None:
    """Corner candidate a_H, V'_H and beta*_H for a support at L below a resistance at H.

    None when H lies outside the band (a_1, b_1) of the support (regime A).
    """
    c = c or consts()
    a_hat, b_hat = band_unit(beta_L)
    a1, b1 = L * a_hat, L * b_hat
    if H >= b1:
        return None

    def f(a: float) -> float:
        return eval_pair(tangent_above_support(a, L, beta_L, c), H, c)[0] - H

    aH = brentq(f, a1 * (1 + 1e-12), L * (1 - 1e-12), xtol=1e-15, rtol=1e-14)
    slope = eval_pair(tangent_above_support(aH, L, beta_L, c), H, c)[1]
    return Corner(aH, slope, (slope - 1.0) / (slope + 1.0), (a1, b1))


def corner_support_above(beta_H: float, H: float, L: float, c=None) -> Corner | None:
    """Corner candidate b_L, V'_L and beta*_L for a support at H above a resistance at L.

    None when L lies below the band (a_2, b_2) of the support (regime A').
    """
    c = c or consts()
    a_hat, b_hat = band_unit(beta_H)
    a2, b2 = H * a_hat, H * b_hat
    if L <= a2:
        return None

    def f(b: float) -> float:
        return eval_pair(tangent_below_level(b, H, beta_H, c), L, c)[0] - L

    bL = brentq(f, H * (1 + 1e-12), b2 * (1 - 1e-12), xtol=1e-15, rtol=1e-14)
    slope = eval_pair(tangent_below_level(bL, H, beta_H, c), L, c)[1]
    return Corner(bL, slope, (1.0 - slope) / (1.0 + slope), (a2, b2))


def residual_27(ab, L: float, beta_L: float, H: float, beta_H: float, c) -> np.ndarray:
    """Residual of system (27): T_{-beta_L}(L) v_kappa(a) - T_{beta_H}(H) v_kappa(b)."""
    a, b = ab
    return tangent_above_support(a, L, beta_L, c) - tangent_below_level(b, H, beta_H, c)


def jacobian_27(ab, L: float, beta_L: float, H: float, beta_H: float, c) -> np.ndarray:
    """Analytic Jacobian of residual_27 in (a, b)."""
    a, b = ab
    ja = crossing_matrix(-beta_L, L, c[0], c[1]) @ dv_kappa(a, *c)
    jb = crossing_matrix(beta_H, H, c[0], c[1]) @ dv_kappa(b, *c)
    return np.column_stack([ja, -jb])


def solve_27(L: float, beta_L: float, H: float, beta_H: float, guess, c=None, tol: float = 1e-11):
    """Root (a, b) of (27) from one initial guess with a < L < H < b, or None."""
    c = c or consts()
    args = (L, beta_L, H, beta_H, c)
    with np.errstate(invalid="ignore", over="ignore"):
        sol = root(residual_27, np.asarray(guess, float), args=args, jac=jacobian_27, method="hybr", tol=1e-14)
    a, b = sol.x
    res = float(np.max(np.abs(residual_27(sol.x, *args))))
    if not (0 < a < L < H < b) or res > tol:
        return None
    return float(a), float(b), res


def all_roots_27(L: float, beta_L: float, H: float, beta_H: float, c=None, n_a: int = 14, n_b: int = 14) -> list:
    """Distinct roots (a, b, residual) of (27) with a < L < H < b, from a multi-start grid."""
    c = c or consts()
    roots_found: list = []
    for a0 in L * np.geomspace(0.1, 0.999, n_a):
        for b0 in H * np.geomspace(1.001, 10.0, n_b):
            r_ = solve_27(L, beta_L, H, beta_H, (a0, b0), c)
            if r_ is not None and not any(abs(r_[0] - q[0]) < 1e-7 and abs(r_[1] - q[1]) < 1e-7 for q in roots_found):
                roots_found.append(r_)
    return roots_found


def candidate_on_grid(L: float, beta_L: float, H: float, beta_H: float, a: float, b: float, n: int, c=None):
    """Candidate V of the (27) root on (a, b): returns x grid, V(x), V(x) - x (pairs per stretch)."""
    c = c or consts()
    pair_low = v_kappa(a, *c)
    pair_mid = tangent_above_support(a, L, beta_L, c)
    pair_high = v_kappa(b, *c)
    x = np.linspace(a, b, n)
    x = np.unique(np.concatenate([x, [L, H]]))
    pairs = np.where((x <= L)[:, None], pair_low, np.where((x <= H)[:, None], pair_mid, pair_high))
    val = pairs[:, 0] * x ** c[0] + pairs[:, 1] * x ** c[1]
    return x, val, val - x


def critical_separation(beta_L: float, beta_H: float, L: float = 1.0) -> float:
    """H_c = L b_hat(beta_L) / a_hat(beta_H) (equation (29))."""
    return L * band_unit(beta_L)[1] / band_unit(beta_H)[0]


class SupportResistance(NamedTuple):
    """Analytic solution of a support/resistance pair."""

    regime: str  # 'A', 'B', 'C' (support below) or "A'", "B'", "C'" (support above)
    band: tuple  # (a, b) continuation band
    corner: Corner | None
    residual: float  # residual of (27) in regime B, else 0


def solve_support_below(beta_L: float, L: float, H: float, beta_H: float, c=None) -> SupportResistance:
    """Theorem 4.5: support at L < resistance at H (beta_H < 0)."""
    c = c or consts()
    cor = corner_support_below(beta_L, L, H, c)
    if cor is None:
        return SupportResistance("A", solve_band(beta_L, L), None, 0.0)
    if beta_H <= cor.beta_star:
        return SupportResistance("C", (cor.m, H), cor, 0.0)
    cand = [r_ for r_ in all_roots_27(L, beta_L, H, beta_H, c) if cor.band_single[0] < r_[0] < cor.m and H < r_[1] < cor.band_single[1]]
    if len(cand) != 1:
        raise RuntimeError(f"regime B: expected one root of (27), found {len(cand)}")
    a, b, res = cand[0]
    return SupportResistance("B", (a, b), cor, res)


def solve_support_above(beta_L: float, L: float, H: float, beta_H: float, c=None) -> SupportResistance:
    """Theorem 4.7: resistance at L (beta_L < 0) below a support at H."""
    c = c or consts()
    cor = corner_support_above(beta_H, H, L, c)
    if cor is None:
        return SupportResistance("A'", solve_band(beta_H, H), None, 0.0)
    if beta_L <= cor.beta_star:
        return SupportResistance("C'", (L, cor.m), cor, 0.0)
    cand = [r_ for r_ in all_roots_27(L, beta_L, H, beta_H, c) if cor.band_single[0] < r_[0] < L and cor.m < r_[1] < cor.band_single[1]]
    if len(cand) != 1:
        raise RuntimeError(f"regime B': expected one root of (27), found {len(cand)}")
    a, b, res = cand[0]
    return SupportResistance("B'", (a, b), cor, res)


def continue_roots(beta_L: float, beta_H: float, H_targets, L: float = 1.0, c=None) -> dict:
    """Root (a, b, residual) of (27) at each target H, continued in H from H_c where (a_1, b_2) is a root.

    None where the continued branch no longer satisfies a < L < H < b.
    """
    c = c or consts()
    a_1 = L * band_unit(beta_L)[0]
    b_H_hat = band_unit(beta_H)[1]
    Hc = critical_separation(beta_L, beta_H, L)
    out: dict = {}
    for direction in (-1, 1):
        targets = sorted((h for h in H_targets if (h - Hc) * direction > 0), key=lambda h: direction * (h - Hc))
        H_prev, guess, alive = Hc, (a_1, Hc * b_H_hat), True
        for h in targets:
            r = None
            for H_step in np.linspace(H_prev, h, max(2, int(abs(h - H_prev) / 0.01) + 1))[1:] if alive else []:
                r = solve_27(L, beta_L, H_step, beta_H, guess, c)
                if r is None:  # the branch leaves the admissible set a < L < H < b
                    alive = False
                    break
                guess = r[:2]
            out[h] = r if alive else None
            H_prev = h
    return out
