"""Two supports: critical separation H_c, merged bands and the spurious root of (27) (Theorem 4.8, Remark 4.9)."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import config
from src.exit_solver import solve_exit
from src.reporting import save_figure, save_table
from src.single_level import band_unit
from src.two_level import all_roots_27, candidate_on_grid, consts, continue_roots, critical_separation

L = config.LEVEL_L
C = consts()


def domination(beta_L: float, beta_H: float, H: float, a: float, b: float) -> dict:
    """Candidate V of the (27) root against g on a dense grid of (a, b)."""
    x, _, d = candidate_on_grid(L, beta_L, H, beta_H, a, b, config.EXP6_DOMINATION_GRID_N, C)
    k = int(np.argmin(d))
    return {"min_V_minus_g": float(d[k]), "argmin_x": float(x[k]), "dominates": bool(d[k] >= -config.EXP6_DOMINATION_TOL)}


def brute_bands(beta_L: float, beta_H: float, H: float):
    sol = solve_exit([L, H], [beta_L, beta_H])
    return sol, [(b["lo"], b["hi"]) for b in sol.bands]


def case_row(beta_L: float, beta_H: float, H: float, root, label: str) -> dict:
    Hc = critical_separation(beta_L, beta_H, L)
    a1, b1 = (L * v for v in band_unit(beta_L))
    a2, b2 = (H * v for v in band_unit(beta_H))
    sol, bands = brute_bands(beta_L, beta_H, H)
    row = {"case": label, "beta_L": beta_L, "beta_H": beta_H, "H": H, "H_c": Hc, "a_1": a1, "b_1": b1, "a_2": a2, "b_2": b2,
           "n_bands_brute": len(bands), "bands_brute": "; ".join(f"({lo:.4f}, {hi:.4f})" for lo, hi in bands)}
    if H >= Hc:
        ok = len(bands) >= 1 and abs(bands[0][0] - a1) < 1e-4 and abs(bands[-1][1] - b2) < 1e-4
        row["brute_matches_disjoint_bands"] = bool(ok)
        gap = (sol.x > b1 * (1 + 1e-6)) & (sol.x < a2 * (1 - 1e-6))
        row["v_equals_g_in_gap"] = bool(not sol.in_band[gap].any()) if gap.any() else True
    else:
        a, b, res = root
        row["a_27"], row["b_27"], row["residual_27"] = a, b, res
        row["brute_matches_27_band"] = bool(len(bands) == 1 and abs(bands[0][0] - a) < 1e-4 and abs(bands[0][1] - b) < 1e-4)
    if root is not None:
        a, b, res = root
        row.update({"root_a": a, "root_b": b, "root_residual": res, **domination(beta_L, beta_H, H, a, b)})
    return row


def specific_cases() -> pd.DataFrame:
    rows = []
    for (bl, bh, H, label) in [(0.6, 0.6, "Hc", "beta=0.6 at H=H_c"), (0.6, 0.6, config.EXP6_MERGED_CASE[2], "beta=0.6 merged"),
                               (0.6, 0.6, config.EXP6_SPURIOUS_CASE[2], "beta=0.6 spurious"),
                               (0.9, 0.9, "Hc", "beta=0.9 at H_c"), (0.9, 0.9, config.EXP6_FIG3_H[0], "Fig 3 beta=0.9 H=2.60"),
                               (0.9, 0.9, config.EXP6_FIG3_H[1], "Fig 3 beta=0.9 H=2.00")]:
        if H == "Hc":
            H = critical_separation(bl, bh, L)
            roots = continue_roots(bl, bh, [H * (1 - 1e-9)], L, C)
            root = roots[H * (1 - 1e-9)]
        else:
            root = continue_roots(bl, bh, [H], L, C)[H]
        rows.append(case_row(bl, bh, H, root, label))
    return pd.DataFrame(rows)


def scan() -> pd.DataFrame:
    rows = []
    Hs = np.linspace(*config.EXP6_H_RANGE, config.EXP6_H_N)
    for bl in config.EXP6_BETA_GRID:
        for bh in config.EXP6_BETA_GRID:
            Hc = critical_separation(bl, bh, L)
            roots = continue_roots(bl, bh, list(Hs), L, C)
            for H in Hs:
                if roots[H] is None:
                    a = b = res = np.nan
                    d = {"min_V_minus_g": np.nan, "argmin_x": np.nan, "dominates": False}
                else:
                    a, b, res = roots[H]
                    d = domination(bl, bh, H, a, b)
                n_bands = len(brute_bands(bl, bh, H)[1])
                rows.append({"beta_L": bl, "beta_H": bh, "H": H, "H_c": Hc, "a": a, "b": b, "residual_27": res, "admissible_root": roots[H] is not None, **d,
                             "H_below_Hc": bool(H < Hc), "n_bands_brute": n_bands, "verdict_matches_Hc": bool(d["dominates"] == (H <= Hc))})
    return pd.DataFrame(rows)


def spurious_detail() -> dict:
    bl, bh, H = config.EXP6_SPURIOUS_CASE
    roots = all_roots_27(L, bl, H, bh, C)
    cont = continue_roots(bl, bh, [H], L, C)[H]
    return {"n_roots_found_multistart": len(roots), "roots": "; ".join(f"({a:.8f}, {b:.8f}, res={r:.1e})" for a, b, r in roots),
            "continued_root_a": cont[0], "continued_root_b": cont[1], "continued_root_residual": cont[2],
            **domination(bl, bh, H, cont[0], cont[1])}


def figure() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, H in zip(axes, config.EXP6_FIG3_H):
        b = config.EXP6_FIG3_BETA
        sol = solve_exit([L, H], [b, b], n=80000, x_min=0.3, x_max=6.0)
        ax.plot(sol.x, sol.v, label="v"), ax.plot(sol.x, sol.x, "--", label="g(x)=x")
        for band in sol.bands:
            ax.axvspan(band["lo"], band["hi"], alpha=0.2, color="tab:green")
        ax.axvline(L, color="gray", lw=0.6), ax.axvline(H, color="gray", lw=0.6)
        ax.set_xlim(0.4, 4.5), ax.set_ylim(0.4, 4.5)
        ax.set_title(f"beta_L=beta_H={b}, H={H} (H_c={critical_separation(b, b):.3f})"), ax.set_xlabel("x"), ax.set_ylabel("value"), ax.legend()
    save_figure(fig, "exp6_fig3")


def run() -> None:
    hc = pd.DataFrame([{"beta_L": bl, "beta_H": bh, "H_c": critical_separation(bl, bh, L)} for bl in config.EXP6_BETA_GRID for bh in config.EXP6_BETA_GRID])
    cases, sc, sp = specific_cases(), scan(), spurious_detail()
    save_table(hc, "exp6_critical_separation"), save_table(cases, "exp6_cases"), save_table(sc, "exp6_scan"), save_table(pd.DataFrame([sp]), "exp6_spurious")
    figure()
    summary = {"scan_points": len(sc), "scan_points_below_Hc": int(sc["H_below_Hc"].sum()), "scan_points_above_Hc": int((~sc["H_below_Hc"]).sum()),
               "dominates_iff_H_le_Hc_all": bool(sc["verdict_matches_Hc"].all()),
               "n_mismatches": int((~sc["verdict_matches_Hc"]).sum()),
               "brute_single_band_iff_H_lt_Hc": bool(((sc["n_bands_brute"] == 1) == sc["H_below_Hc"]).all()),
               "max_residual_27": float(sc["residual_27"].max()),
               "above_Hc_points_with_admissible_root": int((sc["admissible_root"] & ~sc["H_below_Hc"]).sum()),
               "above_Hc_points_without_admissible_root": int((~sc["admissible_root"] & ~sc["H_below_Hc"]).sum()),
               "above_Hc_points_root_fails_domination": int((sc["admissible_root"] & ~sc["H_below_Hc"] & ~sc["dominates"]).sum())}
    save_table(pd.DataFrame([summary]), "exp6_summary")
    pd.set_option("display.width", 250)
    print(hc.to_string()); print(cases.T.to_string()); print(sp); print(summary)
    print(sc[~sc["verdict_matches_Hc"]].to_string())


if __name__ == "__main__":
    run()
