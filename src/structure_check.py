"""Checks of the exit-structure theorem (paper Theorem 3.1) on a brute-force exit solution."""

import numpy as np

from src import config
from src.exit_solver import ExitSolution, band_derivative, band_ends_on_levels
from src.model import pi_of


def check_structure(
    sol: ExitSolution,
    smooth_tol: float = config.EXP2_SMOOTH_FIT_TOL,
    ineq_tol: float = config.EXP2_LEVEL_INEQ_TOL,
) -> dict:
    """Verify Theorem 3.1 (i)-(iv) and the end conditions (19)/(20) for one configuration."""
    levels, betas = sol.f.levels, sol.f.betas
    bands = sol.bands
    supports = [k for k in range(len(levels)) if betas[k] > 0]
    support_in_band = all(any(b["lo"] < levels[k] < b["hi"] for b in bands) for k in supports)
    band_has_support = all(any(b["lo"] < levels[k] < b["hi"] for k in supports) for b in bands)
    no_support_no_band = (len(bands) == 0) if not supports else True
    max_gap = float(np.max(np.abs(sol.eta - sol.h) / np.abs(sol.h)))
    bounded = not any(b["touches_boundary"] for b in bands)

    smooth_dev, ends_on_level, ends_on_support, ineq_ok = [], 0, 0, True
    for b in bands:
        which = band_ends_on_levels(sol, b)
        for end, side, x in (("lo", "above", b["lo"]), ("hi", "below", b["hi"])):
            k = which[end]
            d = band_derivative(sol, b, x, side)
            if k is None:
                smooth_dev.append(abs(d - 1.0))
                continue
            ends_on_level += 1
            beta = betas[k]
            if beta > 0:
                ends_on_support += 1
                ineq_ok = False
                continue
            p = float(pi_of(beta))
            ok = (p - ineq_tol <= d <= 1 + ineq_tol) if end == "hi" else (1 - ineq_tol <= d <= 1 / p + ineq_tol)
            ineq_ok &= bool(ok)
    return {
        "n_supports": len(supports),
        "n_bands": len(bands),
        "support_in_band": bool(support_in_band),
        "band_has_support": bool(band_has_support),
        "no_support_no_band": bool(no_support_no_band),
        "bounded_bands": bool(bounded),
        "max_rel_gap_without_support": max_gap if not supports else np.nan,
        "n_ends_on_level": ends_on_level,
        "n_ends_on_support": ends_on_support,
        "level_end_inequalities_ok": bool(ineq_ok),
        "n_smooth_ends": len(smooth_dev),
        "max_smooth_fit_dev": float(max(smooth_dev)) if smooth_dev else 0.0,
        "smooth_fit_ok": bool(all(s <= smooth_tol for s in smooth_dev)),
    }
