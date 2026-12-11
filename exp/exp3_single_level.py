"""Single-level exit problem: band system (22), premium monotonicity (Lemma 4.2) and inversion (Theorem 4.3)."""

import numpy as np
import pandas as pd

from src import config
from src.exit_solver import solve_exit
from src.reporting import save_table
from src.single_level import band_unit, invert_band, premium_w, solve_band


def table1() -> pd.DataFrame:
    """Table 1 with the brute-force continuation region next to the root of (22), plus the inversion round trip."""
    rows = []
    for beta in config.EXP3_TABLE1_BETAS:
        a, b = solve_band(beta, config.LEVEL_L)
        sol = solve_exit([config.LEVEL_L], [beta])
        bf = sol.bands[0]
        z_inv, beta_inv = invert_band(round(a, 6), round(b, 6))
        z_exact, beta_exact = invert_band(a, b)
        rows.append({"beta": beta, "a": a, "b": b, "width": b - a, "a_brute": bf["lo"], "b_brute": bf["hi"],
                     "n_bands_brute": len(sol.bands), "max_abs_diff_brute": max(abs(bf["lo"] - a), abs(bf["hi"] - b)),
                     "z_inv_from_rounded": z_inv, "beta_inv_from_rounded": beta_inv,
                     "z_inv_exact": z_exact, "beta_inv_exact": beta_exact})
    return pd.DataFrame(rows)


def premium_table() -> pd.DataFrame:
    """w(beta) over beta = 0.05, ..., 0.95 (equation (23))."""
    betas = config.EXP3_PREMIUM_BETAS
    w = np.array([premium_w(b) for b in betas])
    return pd.DataFrame({"beta": betas, "w": w, "increment": np.concatenate(([np.nan], np.diff(w)))})


def scaling_table() -> pd.DataFrame:
    """Homogeneity: the band at level z with coefficient beta is z * (a_hat, b_hat) (Step 7)."""
    rows = []
    for z in config.EXP3_SCALING_LEVELS:
        for beta in config.EXP3_TABLE1_BETAS:
            a, b = solve_band(beta, z)
            ah, bh = band_unit(beta)
            rows.append({"z": z, "beta": beta, "a": a, "b": b, "max_rel_diff_to_scaled": max(abs(a / (z * ah) - 1), abs(b / (z * bh) - 1))})
    return pd.DataFrame(rows)


def resistance_check() -> dict:
    """A single resistance: no band, v = g (brute force)."""
    sol = solve_exit([config.LEVEL_L], [config.EXP3_RESISTANCE_BETA])
    return {"beta": config.EXP3_RESISTANCE_BETA, "closed_form_band_is_none": solve_band(config.EXP3_RESISTANCE_BETA) is None,
            "n_bands_brute": len(sol.bands), "max_abs_v_minus_g": float(np.max(np.abs(sol.v - sol.x)))}


def run() -> None:
    t1, pw, sc, res = table1(), premium_table(), scaling_table(), resistance_check()
    save_table(t1, "exp3_table1")
    save_table(pw, "exp3_premium")
    save_table(sc, "exp3_scaling")
    summary = {
        "w_min": pw["w"].iloc[0], "w_max": pw["w"].iloc[-1], "w_strictly_increasing": bool(np.all(np.diff(pw["w"]) > 0)),
        "max_abs_diff_brute_vs_22": t1["max_abs_diff_brute"].max(),
        "max_scaling_rel_diff": sc["max_rel_diff_to_scaled"].max(),
        "inversion_z_0p3_rounded": float(t1.loc[t1.beta == 0.30, "z_inv_from_rounded"].iloc[0]),
        "inversion_beta_0p3_rounded": float(t1.loc[t1.beta == 0.30, "beta_inv_from_rounded"].iloc[0]),
        "max_inversion_z_err_rounded": float((t1["z_inv_from_rounded"] - 1).abs().max()),
        "max_inversion_beta_err_rounded": float((t1["beta_inv_from_rounded"] - t1["beta"]).abs().max()),
        **{f"resistance_{k}": v for k, v in res.items()},
    }
    save_table(pd.DataFrame([summary]), "exp3_summary")
    print(t1.to_string()); print(pw.to_string()); print(sc.to_string()); print(summary)


if __name__ == "__main__":
    run()
