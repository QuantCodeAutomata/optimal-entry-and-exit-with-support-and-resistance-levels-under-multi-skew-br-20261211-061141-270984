"""A support above a resistance: the stop-loss threshold beta*_L (Theorem 4.7)."""

import numpy as np
import pandas as pd

from src import config
from src.exit_solver import band_containing, band_derivative, solve_exit
from src.reporting import save_table
from src.single_level import band_unit
from src.two_level import corner_support_above, solve_support_above

L, H, BETA_H = config.LEVEL_L, config.EXP5_H, config.EXP5_BETA_H


def case_row(beta_L: float, label: str, H_: float = H, beta_H: float = BETA_H) -> dict:
    """Analytic regime outcome (Theorem 4.7) next to the brute-force band containing H."""
    res = solve_support_above(beta_L, L, H_, beta_H)
    sol = solve_exit([L, H_], [beta_L, beta_H])
    bf = band_containing(sol, H_)
    a, b = res.band
    row = {"case": label, "beta_L": beta_L, "regime": res.regime, "a": a, "b": b, "a_brute": bf["lo"], "b_brute": bf["hi"],
           "n_bands_brute": len(sol.bands), "max_abs_diff_brute": max(abs(bf["lo"] - a), abs(bf["hi"] - b)), "residual_27": res.residual}
    if res.regime == "C'":
        row["v_prime_Lplus_brute"] = band_derivative(sol, bf, L, "above")
        row["V_prime_L"] = res.corner.slope
        row["v_prime_Lminus"] = 1.0
    return row


def run() -> None:
    cor = corner_support_above(BETA_H, H, L)
    a_hat, b_hat = band_unit(BETA_H)
    head = {"a_2": H * a_hat, "b_2": H * b_hat, "b_L": cor.m, "V_prime_L": cor.slope, "beta_star_L": cor.beta_star}
    rows = [case_row(b, "B'") for b in config.EXP5_BETAS_B] + [case_row(b, "C'") for b in config.EXP5_BETAS_C]
    n = config.EXP5_SCAN_N
    scan = pd.DataFrame([case_row(cor.beta_star * (1 - k / (n + 1)), "scan") for k in range(1, n + 1)])
    a_case = config.EXP5_REGIME_A_CASE
    reg_a = case_row(-0.5, "A'", H_=a_case[0], beta_H=a_case[1])
    cases = pd.DataFrame(rows + [reg_a])
    save_table(pd.DataFrame([head]), "exp5_thresholds"), save_table(cases, "exp5_cases"), save_table(scan, "exp5_scan")
    s = scan.sort_values("beta_L")
    c = cases[cases["regime"] == "C'"]
    summary = {
        **head,
        "max_abs_diff_brute_cases": cases["max_abs_diff_brute"].max(),
        "max_abs_diff_brute_scan": scan["max_abs_diff_brute"].max(),
        "scan_a_strictly_decreasing_in_beta_L": bool(np.all(np.diff(s["a"]) < 0)),
        "scan_a_in_a2_L": bool(((s["a"] > head["a_2"]) & (s["a"] < L)).all()),
        "scan_b_in_bL_b2": bool(((s["b"] > head["b_L"]) & (s["b"] < head["b_2"])).all()),
        "regime_C_same_band_for_all_beta_L_below_threshold": bool((c["b"] - c["b"].iloc[0]).abs().max() < 1e-12),
        "regime_C_max_vprime_gap_to_VpL": float((c["v_prime_Lplus_brute"] - c["V_prime_L"]).abs().max()),
        "regime_C_ineq20_holds": bool(all(1 <= r.V_prime_L <= (1 - r.beta_L) / (1 + r.beta_L) for r in c.itertuples())),
        "regime_A_band": f"({reg_a['a']:.6f}, {reg_a['b']:.6f})",
    }
    save_table(pd.DataFrame([summary]), "exp5_summary")
    print(head); print(cases.to_string()); print(scan[["beta_L", "a", "b", "max_abs_diff_brute"]].to_string()); print(summary)


if __name__ == "__main__":
    run()
