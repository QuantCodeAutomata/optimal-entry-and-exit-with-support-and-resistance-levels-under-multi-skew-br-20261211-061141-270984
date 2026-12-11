"""Entry without transaction costs: buying sets for one and two supports (Theorem 5.2, Corollaries 5.3 and 5.4)."""

import numpy as np
import pandas as pd

from src import config
from src.entry_solver import node_formula, solve_entry_brute, window_rule
from src.exit_solver import solve_exit
from src.model import phi, psi
from src.reporting import save_table
from src.single_level import G, band_unit, premium_w
from src.two_level import consts, continue_roots, critical_separation, solve_support_below

L = config.LEVEL_L
C = consts()


def contact_levels(sol, ent, levels) -> list[float]:
    """Levels of the grid contact set of the entry solution (all contacts must be levels)."""
    xs = sol.x[ent.contacts]
    hit = [float(z) for z in levels if np.any(np.isclose(xs, z, rtol=1e-12))]
    assert len(hit) == len(xs), f"contacts off the levels: {xs}"
    return hit


def corollary_5_3(sol, zeta: float, W_zeta: float) -> np.ndarray:
    """V(x) = W(zeta) E_x[exp(-r tau_zeta)] (Corollary 5.3) from psi_r below and phi_r above zeta."""
    f, x = sol.f, sol.x
    below = psi(f, x) / psi(f, zeta)
    above = phi(f, x) / phi(f, zeta)
    return W_zeta * np.where(x <= zeta, below, above)


def table3() -> pd.DataFrame:
    rows = []
    for H, beta_H in config.EXP7_TABLE3_ROWS:
        beta_L = config.EXP7_TABLE3_BETA_L
        res = solve_support_below(beta_L, L, H, beta_H, C)
        sol = solve_exit([L, H], [beta_L, beta_H])
        ent = solve_entry_brute(sol)
        W_brute = float(ent.W[sol.level_idx[0]])
        W_analytic = float(G(L, res.band[0], *C) - L)
        V_cor = corollary_5_3(sol, L, W_analytic)
        _, contact_formula = node_formula(sol.f, sol.x, np.array([L]), np.array([W_analytic]))
        rows.append({"H": H, "beta_H": beta_H, "regime": res.regime, "band_a": res.band[0], "band_b": res.band[1],
                     "W_L_analytic": W_analytic, "W_L_brute": W_brute, "abs_diff_W": abs(W_analytic - W_brute),
                     "entry_brute": str(contact_levels(sol, ent, [L, H])), "entry_formula": str(list(contact_formula)),
                     "max_abs_diff_V_brute_vs_cor53": float(np.max(np.abs(ent.V - V_cor)))})
    return pd.DataFrame(rows)


def two_support_premia(H: float, beta_L: float, beta_H: float) -> tuple[float, float, str]:
    """W(L), W(H) from the analytic exit solution: disjoint bands W(z) = z w(beta_z), merged band G_z(m) - z."""
    Hc = critical_separation(beta_L, beta_H, L)
    if H >= Hc:
        return L * premium_w(beta_L), H * premium_w(beta_H), "disjoint"
    a, b, _ = continue_roots(beta_L, beta_H, [H], L, C)[H]
    return float(G(L, a, *C) - L), float(G(H, b, *C) - H), "merged"


def table4() -> pd.DataFrame:
    rows = []
    for H, beta_L, beta_H in config.EXP7_TABLE4_ROWS:
        W_L, W_H, kind = two_support_premia(H, beta_L, beta_H)
        sol = solve_exit([L, H], [beta_L, beta_H])
        ent = solve_entry_brute(sol)
        rule = window_rule(sol.f, L, H, W_L, W_H)
        V_formula, contact_formula = node_formula(sol.f, sol.x, np.array([L, H]), np.array([W_L, W_H]))
        brute = contact_levels(sol, ent, [L, H])
        rows.append({"H": H, "beta_L": beta_L, "beta_H": beta_H, "bands": kind, "H_c": critical_separation(beta_L, beta_H, L),
                     "W_L": W_L, "W_H": W_H, "W_L_brute": float(ent.W[sol.level_idx[0]]), "W_H_brute": float(ent.W[sol.level_idx[1]]),
                     "rho": rule["rho"], "rho_low": rule["rho_low"], "rho_high": rule["rho_high"],
                     "entry_window_rule": str(rule["entry"]), "entry_brute": str(brute), "entry_node_formula": str(list(contact_formula)),
                     "rule_matches_brute": sorted(rule["entry"]) == sorted(brute),
                     "max_abs_diff_V_brute_vs_formula": float(np.max(np.abs(ent.V - V_formula))),
                     "entry_subset_of_supports": all(z in (L, H) for z in brute)})
    return pd.DataFrame(rows)


def run() -> None:
    t3, t4 = table3(), table4()
    save_table(t3, "exp7_table3"), save_table(t4, "exp7_table4")
    summary = {"table3_max_abs_diff_V": float(t3["max_abs_diff_V_brute_vs_cor53"].max()),
               "table3_max_abs_diff_W": float(t3["abs_diff_W"].max()),
               "table3_entry_all_L": bool((t3["entry_brute"] == f"[{L}]").all()),
               "table4_rule_matches_brute_all": bool(t4["rule_matches_brute"].all()),
               "table4_max_abs_diff_V": float(t4["max_abs_diff_V_brute_vs_formula"].max()),
               "table4_outcomes": "; ".join(sorted(set(t4["entry_window_rule"]))),
               "entry_subset_of_supports_all": bool(t4["entry_subset_of_supports"].all())}
    save_table(pd.DataFrame([summary]), "exp7_summary")
    pd.set_option("display.width", 250)
    print(t3.T.to_string()); print(t4.T.to_string()); print(summary)


if __name__ == "__main__":
    run()
