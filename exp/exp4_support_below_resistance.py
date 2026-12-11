"""A support below a resistance: corner candidates, the threshold beta*_H and the three regimes (Theorem 4.5)."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import config
from src.exit_solver import band_containing, band_derivative, solve_exit
from src.reporting import save_table, save_figure
from src.two_level import corner_support_below, solve_support_below

L = config.LEVEL_L


def case_row(beta_L: float, H: float, beta_H: float, label: str) -> dict:
    """Analytic regime outcome (Theorem 4.5) next to the brute-force band containing L."""
    res = solve_support_below(beta_L, L, H, beta_H)
    sol = solve_exit([L, H], [beta_L, beta_H])
    bf = band_containing(sol, L)
    a, b = res.band
    row = {"case": label, "beta_L": beta_L, "H": H, "beta_H": beta_H, "regime": res.regime, "a": a, "b": b,
           "a_brute": bf["lo"], "b_brute": bf["hi"], "n_bands_brute": len(sol.bands),
           "max_abs_diff_brute": max(abs(bf["lo"] - a), abs(bf["hi"] - b)), "residual_27": res.residual}
    if res.regime == "C":
        row["v_prime_Hminus_brute"] = band_derivative(sol, bf, H, "below")
        row["V_prime_H"] = res.corner.slope
    return row


def table2() -> pd.DataFrame:
    rows = []
    for H in config.EXP4_TABLE2_H:
        cor = corner_support_below(config.EXP4_TABLE2_BETA_L, L, H)
        rows.append({"H": H, "a_1": cor.band_single[0], "b_1": cor.band_single[1], "a_H": cor.m, "V_prime_H": cor.slope, "beta_star_H": cor.beta_star})
    return pd.DataFrame(rows)


def regime_rows() -> pd.DataFrame:
    rows = []
    for beta_L, H, bhs in config.EXP4_REGIME_A_CASES:
        for bh in bhs:
            rows.append(case_row(beta_L, H, bh, "regime A"))
    bl = config.EXP4_TABLE2_BETA_L
    for H in config.EXP4_TABLE2_H:
        star = corner_support_below(bl, L, H).beta_star
        for m in config.EXP4_BELOW_MARGINS:
            rows.append(case_row(bl, H, star - m, f"Table 2 H={H}: below threshold"))
        for fr in config.EXP4_ABOVE_FRACTIONS:
            rows.append(case_row(bl, H, fr * star, f"Table 2 H={H}: above threshold"))
    for bh in config.EXP4_FIG2_BETAS:
        rows.append(case_row(bl, config.EXP4_FIG2_H, bh, "Fig 2"))
    return pd.DataFrame(rows)


def transition_scan() -> pd.DataFrame:
    """Proposition 4.6: 40 values beta*_H + (0 - beta*_H) k/41 at H = 1.15, with the brute-force band."""
    bl, H = config.EXP4_TABLE2_BETA_L, config.EXP4_FIG2_H
    cor = corner_support_below(bl, L, H)
    n = config.EXP4_SCAN_N
    rows = []
    for k in range(1, n + 1):
        bh = cor.beta_star * (1 - k / (n + 1))
        rows.append(case_row(bl, H, bh, "scan"))
    df = pd.DataFrame(rows)
    df["a_H"], df["b_1"], df["a_1"] = cor.m, cor.band_single[1], cor.band_single[0]
    return df


def figure() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    specs = [(config.EXP4_TABLE2_BETA_L, 1.60, -0.30, "(a) regime A"), (config.EXP4_TABLE2_BETA_L, 1.15, config.EXP4_FIG2_BETAS[0], "(b) regime B"),
             (config.EXP4_TABLE2_BETA_L, 1.15, config.EXP4_FIG2_BETAS[1], "(c) regime C")]
    for ax, (bl, H, bh, title) in zip(axes, specs):
        sol = solve_exit([L, H], [bl, bh], n=60000, x_min=0.3, x_max=3.0)
        ax.plot(sol.x, sol.v, label="v"), ax.plot(sol.x, sol.x, "--", label="g(x)=x")
        for band in sol.bands:
            ax.axvspan(band["lo"], band["hi"], alpha=0.2, color="tab:green")
        ax.axvline(L, color="gray", lw=0.6), ax.axvline(H, color="tab:red", lw=0.6)
        ax.set_xlim(0.4, 2.0), ax.set_ylim(0.4, 2.0)
        ax.set_title(f"{title}: beta_L={bl}, H={H}, beta_H={bh}"), ax.set_xlabel("x"), ax.set_ylabel("value"), ax.legend()
    save_figure(fig, "exp4_fig2")


def run() -> None:
    t2, rr, sc = table2(), regime_rows(), transition_scan()
    save_table(t2, "exp4_table2"), save_table(rr, "exp4_cases"), save_table(sc, "exp4_scan")
    cd = sc.sort_values("beta_H")
    b_inc = bool(np.all(np.diff(cd["b"]) > 0)) and bool(np.all(np.diff(cd["a"]) < 0))
    below = rr[rr["case"].str.contains("below threshold")]
    summary = {
        "max_abs_diff_brute_all_cases": rr["max_abs_diff_brute"].max(),
        "max_abs_diff_brute_scan": sc["max_abs_diff_brute"].max(),
        "scan_b_strictly_increasing_a_strictly_decreasing_in_beta_H": b_inc,
        "scan_b_range": f"({cd['b'].min():.6f}, {cd['b'].max():.6f}) within (H, b_1)=({config.EXP4_FIG2_H}, {sc['b_1'].iloc[0]:.6f})",
        "scan_a_range": f"({cd['a'].min():.6f}, {cd['a'].max():.6f}) within (a_1, a_H)=({sc['a_1'].iloc[0]:.6f}, {sc['a_H'].iloc[0]:.6f})",
        "scan_first_point_distance_to_corner": float(max(abs(cd["a"].iloc[0] - sc["a_H"].iloc[0]), abs(cd["b"].iloc[0] - config.EXP4_FIG2_H))),
        "regime_C_same_band_for_all_beta_H_below_threshold": bool((below.groupby("H")["a"].agg(lambda v: v.max() - v.min()) < 1e-12).all()),
        "regime_C_max_vprime_gap_to_VpH": float((below["v_prime_Hminus_brute"] - below["V_prime_H"]).abs().max()),
        "regime_C_all_vprime_below_1": bool((below["v_prime_Hminus_brute"] < 1).all()),
    }
    save_table(pd.DataFrame([summary]), "exp4_summary")
    figure()
    print(t2.to_string()); print(rr.to_string()); print(sc[["beta_H", "a", "b", "max_abs_diff_brute"]].to_string()); print(summary)


if __name__ == "__main__":
    run()
