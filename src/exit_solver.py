"""Brute-force exit solver (paper Appendix B): v = phi_r * (C g_hat) o F.

The exit value of the multi-skew model is the least concave majorant eta of
g_hat(y) = x / phi_r(x), y = F(x), computed on a geometric grid with the levels
inserted as grid points and the origin prepended (Dayanik-Karatzas transform).
"""

from typing import NamedTuple

import numpy as np

from src import config
from src.hull import upper_hull
from src.model import (
    Fundamental,
    build_fundamental,
    coordinate_F,
    g_hat_value,
    pair_xderiv,
    phi,
    psi,
    stretch_index,
)


class ExitSolution(NamedTuple):
    """Result of the brute-force exit problem on a grid."""

    f: Fundamental
    x: np.ndarray  # price grid
    y: np.ndarray  # concave coordinate F(x)
    h: np.ndarray  # g_hat on the grid, x / phi_r(x)
    eta: np.ndarray  # least concave majorant of g_hat at y
    v: np.ndarray  # exit value phi_r(x) eta(F(x))
    level_idx: np.ndarray  # grid indices of the levels
    vertices: np.ndarray  # grid indices of hull vertices (-1 is the prepended origin)
    in_band: np.ndarray  # boolean: eta > h (relative tolerance)
    bands: list  # list of band dicts, see _extract_bands


def make_grid(levels, n: int = config.GRID_N_RUN, x_min: float = config.GRID_X_MIN, x_max: float = config.GRID_X_MAX):
    """Geometric grid of n points whose nearest points to the levels are replaced by the levels."""
    levels = np.asarray(levels, dtype=float)
    if not (x_min < levels.min() and levels.max() < x_max):
        raise ValueError("levels must lie strictly inside the grid range")
    x = np.geomspace(x_min, x_max, n)
    used: set[int] = set()
    idx = []
    for z in levels:
        k = int(np.argmin(np.abs(np.log(x) - np.log(z))))
        while k in used:
            k += 1
        used.add(k)
        x[k] = z
        idx.append(k)
    if np.any(np.diff(x) <= 0):
        raise ValueError("grid is not strictly increasing after inserting the levels")
    return x, np.array(idx, dtype=np.int64)


def _extract_bands(f, x, y, h, eta, vertices, in_band):
    """Bands = hull edges that skip grid points lying strictly below the majorant."""
    bands = []
    for a, b in zip(vertices[:-1], vertices[1:]):
        if b <= a + 1 or not in_band[a + 1 : b].any():
            continue
        ya, ha = (y[a], h[a]) if a >= 0 else (0.0, 0.0)
        slope = (h[b] - ha) / (y[b] - ya)
        bands.append(
            {
                "lo": float(x[a]) if a >= 0 else float(x[0]),
                "hi": float(x[b]),
                "lo_idx": int(a),
                "hi_idx": int(b),
                "A": float(ha - slope * ya),
                "B": float(slope),
                "touches_boundary": bool(a < 0 or b >= len(x) - 1),
            }
        )
    return bands


def solve_exit(
    levels,
    betas,
    n: int = config.GRID_N_RUN,
    x_min: float = config.GRID_X_MIN,
    x_max: float = config.GRID_X_MAX,
    tol: float = config.BAND_TOL,
) -> ExitSolution:
    """Exit value of the model with the given levels and skew coefficients by least concave majorant."""
    levels = np.asarray(levels, dtype=float)
    betas = np.asarray(betas, dtype=float)
    f = build_fundamental(levels, betas)
    x, level_idx = make_grid(levels, n, x_min, x_max)
    y = coordinate_F(f, x)
    h = g_hat_value(f, x)
    yy = np.concatenate(([0.0], y))
    hh = np.concatenate(([0.0], h))
    hull = upper_hull(yy, hh) - 1
    eta = np.interp(y, yy[hull + 1], hh[hull + 1])
    v = phi(f, x) * eta
    in_band = (eta - h) > tol * np.abs(h)
    bands = _extract_bands(f, x, y, h, eta, hull, in_band)
    return ExitSolution(f, x, y, h, eta, v, level_idx, hull, in_band, bands)


def band_derivative(sol: ExitSolution, band: dict, x: float, side: str) -> float:
    """One-sided derivative v'(x) of the exit value on a band: v = A phi_r + B psi_r there.

    The derivative is taken with the stretch pair below ('below') or above ('above') x.
    """
    f = sol.f
    k = int(stretch_index(f.levels, x, side))
    pair = band["A"] * f.phi_pairs[k] + band["B"] * f.psi_pairs[k]
    return float(pair_xderiv(pair[None, :], 0, x, f.alpha1, f.alpha2) / x)


def band_value(sol: ExitSolution, band: dict, x) -> np.ndarray:
    """v(x) = A phi_r(x) + B psi_r(x) on a band (value, continuous at levels)."""
    x = np.asarray(x, dtype=float)
    return band["A"] * phi(sol.f, x) + band["B"] * psi(sol.f, x)


def band_ends_on_levels(sol: ExitSolution, band: dict) -> dict:
    """Which ends of the band fall on a level: {'lo': level number or None, 'hi': ...}."""
    pos = {int(i): k for k, i in enumerate(sol.level_idx)}
    return {"lo": pos.get(band["lo_idx"]), "hi": pos.get(band["hi_idx"])}


def band_containing(sol: ExitSolution, x: float) -> dict | None:
    """The band with lo <= x <= hi (closed, so a band ending exactly at the level counts), or None."""
    for band in sol.bands:
        if band["lo"] <= x <= band["hi"]:
            return band
    return None
