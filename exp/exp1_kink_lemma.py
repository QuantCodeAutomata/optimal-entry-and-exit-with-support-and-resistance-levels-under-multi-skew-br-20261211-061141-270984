"""Kink-lemma verification: slope jumps of the transformed payoff at levels (Lemma 2.12)."""

import numpy as np
import pandas as pd

from src import config
from src.kink import analytic_jump, jump_from_slopes, measured_jump, stretch_checks
from src.model import build_fundamental, crossing_matrix, roots
from src.reporting import save_table


def crossing_sanity(n: int = 200, seed: int = 0) -> float:
    """Max violation of continuity / transmission for p_below = T_beta(z) p_above on random pairs."""
    rng = np.random.default_rng(seed)
    a1, a2 = roots()
    worst = 0.0
    for _ in range(n):
        beta, z, p = rng.uniform(-0.9, 0.9), rng.uniform(0.3, 3), rng.normal(size=2)
        q = crossing_matrix(beta, z, a1, a2) @ p
        e, de = np.array([z**a1, z**a2]), np.array([a1 * z**a1, a2 * z**a2])
        worst = max(worst, abs(e @ q - e @ p), abs((1 + beta) * (de @ p) - (1 - beta) * (de @ q)))
    return float(worst)


def run() -> dict:
    jump_rows, stretch_rows = [], []
    for signs in config.EXP1_SIGN_PATTERNS:
        betas = np.array([s * config.EXP1_ABS_BETA for s in signs])
        f = build_fundamental(np.array(config.EXP1_LEVELS), betas)
        for k, z in enumerate(config.EXP1_LEVELS):
            exact = analytic_jump(f, k)
            meas = measured_jump(f, k)
            best = meas["richardson"]
            jump_rows.append(
                {
                    "beta_1": betas[0],
                    "beta_2": betas[1],
                    "level": z,
                    "beta_z": betas[k],
                    "jump_formula_16": exact,
                    "jump_slope_formula_17": jump_from_slopes(f, k),
                    **{f"jump_{key}": v for key, v in meas.items()},
                    "rel_err_richardson": abs(best - exact) / abs(exact),
                    "rel_err_fd_finest": abs(meas[f"fd_h={min(config.EXP1_FD_STEPS):g}"] - exact) / abs(exact),
                    "sign_ok": bool(np.sign(exact) == np.sign(betas[k])),
                }
            )
        for row in stretch_checks(f, config.EXP1_X_MIN, config.EXP1_X_MAX, config.EXP1_SLOPE_GRID_N):
            stretch_rows.append({"beta_1": betas[0], "beta_2": betas[1], **row})
    jumps, stretches = pd.DataFrame(jump_rows), pd.DataFrame(stretch_rows)
    save_table(jumps, "exp1_jumps")
    save_table(stretches, "exp1_stretches")
    summary = {
        "crossing_matrix_max_violation": crossing_sanity(),
        "max_rel_err_richardson": float(jumps["rel_err_richardson"].max()),
        "max_rel_err_formula17": float((abs(jumps["jump_slope_formula_17"] - jumps["jump_formula_16"]) / abs(jumps["jump_formula_16"])).max()),
        "all_signs_ok": bool(jumps["sign_ok"].all()),
        "all_slopes_decreasing": bool(stretches["slope_strictly_decreasing"].all()),
        "max_second_relerr": float(stretches["max_second_relerr"].max()),
    }
    save_table(pd.DataFrame([summary]), "exp1_summary")
    print(jumps.to_string())
    print(stretches.to_string())
    print(summary)
    return summary


if __name__ == "__main__":
    run()
