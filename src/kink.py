"""Kink lemma (paper Lemma 2.12 / 2.13): slope jump of g_hat at a level, concavity between levels."""

import numpy as np

from src import config
from src.model import (
    Fundamental,
    coordinate_F,
    g_hat_second,
    g_hat_slope,
    g_hat_value,
    invert_F,
    phi,
    wronskian,
)

# One-sided 5-point stencil (fourth order): f'(0) ~ (-25 f0 + 48 f1 - 36 f2 + 16 f3 - 3 f4) / (12 h)
_STENCIL = np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) / 12.0


def analytic_jump(f: Fundamental, k: int) -> float:
    """Equation (16) with f = g: g_hat'(y_z+) - g_hat'(y_z-) = 2 beta phi_r(z) / ((1 - beta) W(z-))."""
    z, beta = float(f.levels[k]), float(f.betas[k])
    return float(2.0 * beta * phi(f, z) / ((1.0 - beta) * wronskian(f, z, "below")))


def jump_from_slopes(f: Fundamental, k: int) -> float:
    """Jump of the slope formula (17), Phi/W, taken on the two sides of the level."""
    z = float(f.levels[k])
    return float(g_hat_slope(f, z, "above") - g_hat_slope(f, z, "below"))


def g_hat_at_y(f: Fundamental, y) -> np.ndarray:
    """g_hat(y) = (g / phi_r)(F^{-1}(y)) with F^{-1} by bisection."""
    return g_hat_value(f, invert_F(f, y))


def one_sided_slope(f: Fundamental, k: int, side: int, h_rel: float) -> float:
    """One-sided finite-difference slope of g_hat at y_z; side = +1 (right) or -1 (left), step h_rel * y_z."""
    z = float(f.levels[k])
    y_z = float(coordinate_F(f, z))
    h = h_rel * y_z
    ys = y_z + side * h * np.arange(5)
    vals = g_hat_at_y(f, ys)
    vals[0] = float(g_hat_value(f, z))
    return float(side * (_STENCIL @ vals) / h)


def richardson(f: Fundamental, k: int, side: int, h_rels) -> float:
    """Richardson extrapolation (fourth-order stencil, error ~ h^4) over two step sizes h, h/2."""
    h1, h2 = max(h_rels), min(h_rels)
    d1, d2 = one_sided_slope(f, k, side, h1), one_sided_slope(f, k, side, h2)
    q = (h1 / h2) ** 4
    return (q * d2 - d1) / (q - 1.0)


def measured_jump(f: Fundamental, k: int, h_rels=config.EXP1_FD_STEPS) -> dict:
    """Finite-difference jump at level k for several steps and after extrapolation."""
    out = {}
    for h in h_rels:
        out[f"fd_h={h:g}"] = one_sided_slope(f, k, +1, h) - one_sided_slope(f, k, -1, h)
    out["richardson"] = richardson(f, k, +1, h_rels) - richardson(f, k, -1, h_rels)
    return out


def stretch_checks(f: Fundamental, x_min: float, x_max: float, n_per_stretch: int) -> list[dict]:
    """Per level-free stretch: slope strictly decreasing in y, Phi/W vs differenced g_hat, (15) vs differenced slope."""
    edges = np.concatenate(([x_min], f.levels, [x_max]))
    rows = []
    for s in range(len(edges) - 1):
        lo, hi = edges[s], edges[s + 1]
        span = np.log(hi / lo)
        x = lo * np.exp(span * np.linspace(1e-3, 1 - 1e-3, n_per_stretch))
        side = "above" if s > 0 else "below"
        slope = g_hat_slope(f, x, side)
        y = coordinate_F(f, x)
        h = g_hat_value(f, x)
        fd_slope = np.diff(h) / np.diff(y)
        mid_slope = 0.5 * (slope[1:] + slope[:-1])
        fd2 = np.diff(slope) / np.diff(y)
        mid_x = np.sqrt(x[1:] * x[:-1])
        second = g_hat_second(f, mid_x)
        sl = slice(1, -1)  # skip the stretch ends where differencing meets the level
        rows.append(
            {
                "stretch": s,
                "x_lo": float(lo),
                "x_hi": float(hi),
                "slope_strictly_decreasing": bool(np.all(np.diff(slope) < 0)),
                "max_slope_fd_relerr": float(np.max(np.abs(fd_slope - mid_slope) / np.abs(mid_slope))),
                "max_second_relerr": float(np.max(np.abs(fd2[sl] - second[sl]) / np.abs(second[sl]))),
                "max_second_value": float(np.max(second)),
            }
        )
    return rows
