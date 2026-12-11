"""Entry with proportional and fixed transaction costs over 95 random three-level configurations (Theorem 5.2)."""

import itertools

import numpy as np
import pandas as pd

from data.generate_synthetic import random_configs
from src import config
from src.entry_solver import node_formula, premium_at_nodes, solve_entry_brute
from src.exit_solver import solve_exit
from src.reporting import save_table


def cost_combinations() -> list[tuple[float, float, float]]:
    """All (eps, eps', eps0) combinations of the paper's cost sets (18 of them)."""
    return list(itertools.product(config.EXP8_EPS, config.EXP8_EPS_PRIME, config.EXP8_EPS0))


def check_config(i: int, levels: np.ndarray, betas: np.ndarray, costs: tuple[float, float, float]) -> dict:
    """Brute-force entry value against the node formula (31)-(32) for one configuration and cost triple."""
    eps, eps_p, eps0 = costs
    sol = solve_exit(levels, betas)
    ent = solve_entry_brute(sol, eps, eps_p, eps0)
    supports = levels[betas > 0]
    W_nodes = premium_at_nodes(sol, supports, eps, eps_p, eps0) if len(supports) else np.empty(0)
    Z_c = supports[W_nodes > 0]
    V_formula, gamma = node_formula(sol.f, sol.x, supports, W_nodes)
    brute = sol.x[ent.contacts]
    same = len(brute) == len(gamma) and bool(np.allclose(np.sort(brute), np.sort(gamma), rtol=1e-12))
    off = np.ones(len(sol.x), bool)
    off[ent.contacts] = False
    off &= ent.W > 0
    return {"config": i, **{f"z{j+1}": z for j, z in enumerate(levels)}, **{f"beta{j+1}": b for j, b in enumerate(betas)},
            "eps": eps, "eps_prime": eps_p, "eps0": eps0, "n_supports": len(supports), "n_Zc": len(Z_c),
            "n_contacts_brute": len(brute), "n_contacts_formula": len(gamma), "contact_sets_equal": same,
            "contacts_subset_of_Zc": all(np.isclose(Z_c, c, rtol=1e-12).any() for c in brute),
            "max_abs_diff_V": float(np.max(np.abs(ent.V - V_formula))),
            "V_exceeds_W_off_contacts": bool(np.all(ent.V[off] > ent.W[off])) if off.any() else True,
            "V_identically_zero_brute": bool(np.all(ent.V == 0.0))}


def histogram_by_cost_triple(cfgs: list) -> pd.DataFrame:
    """Contact-set size histogram of the node formula over all configurations for each cost triple (sensitivity to the pairing)."""
    combos = cost_combinations()
    counts = np.zeros((len(combos), 4), dtype=int)
    for levels, betas in cfgs:
        sol = solve_exit(levels, betas)
        supports = levels[betas > 0]
        for k, (eps, eps_p, eps0) in enumerate(combos):
            W_nodes = premium_at_nodes(sol, supports, eps, eps_p, eps0) if len(supports) else np.empty(0)
            counts[k, len(node_formula(sol.f, sol.x, supports, W_nodes)[1])] += 1
    return pd.DataFrame([{"eps": c[0], "eps_prime": c[1], "eps0": c[2], **{f"contacts_{j}": int(counts[k, j]) for j in range(4)}}
                         for k, c in enumerate(combos)])


def seed_sweep(seeds: tuple[int, ...]) -> pd.DataFrame:
    """Contact-set size histogram of the node formula (costs cycled over the 18 combinations) for several RNG seeds."""
    combos = cost_combinations()
    rows = []
    for seed in seeds:
        cfgs = random_configs(config.EXP8_N_CONFIGS, config.EXP8_N_LEVELS, config.EXP8_LEVEL_RANGE, config.EXP8_ABS_BETA_RANGE, seed)
        counts = [0, 0, 0, 0]
        for i, (levels, betas) in enumerate(cfgs):
            sol = solve_exit(levels, betas)
            supports = levels[betas > 0]
            W_nodes = premium_at_nodes(sol, supports, *combos[i % len(combos)]) if len(supports) else np.empty(0)
            counts[len(node_formula(sol.f, sol.x, supports, W_nodes)[1])] += 1
        rows.append({"seed": seed, **{f"contacts_{j}": c for j, c in enumerate(counts)}})
    return pd.DataFrame(rows)


def run() -> None:
    cfgs = random_configs(config.EXP8_N_CONFIGS, config.EXP8_N_LEVELS, config.EXP8_LEVEL_RANGE, config.EXP8_ABS_BETA_RANGE, config.EXP8_SEED)
    combos = cost_combinations()
    df = pd.DataFrame([check_config(i, lv, bt, combos[i % len(combos)]) for i, (lv, bt) in enumerate(cfgs)])
    hist = df["n_contacts_formula"].value_counts().reindex([0, 1, 2, 3], fill_value=0)
    summary = {"n_configs": len(df), "contacts_0": int(hist[0]), "contacts_1": int(hist[1]), "contacts_2": int(hist[2]), "contacts_3": int(hist[3]),
               "max_abs_diff_V": float(df["max_abs_diff_V"].max()), "value_tol": config.EXP8_VALUE_TOL,
               "all_values_within_tol": bool((df["max_abs_diff_V"] <= config.EXP8_VALUE_TOL).all()),
               "contact_sets_equal_all": bool(df["contact_sets_equal"].all()), "contacts_subset_of_Zc_all": bool(df["contacts_subset_of_Zc"].all()),
               "V_exceeds_W_off_contacts_all": bool(df["V_exceeds_W_off_contacts"].all()),
               "n_Zc_le_n_supports_all": bool((df["n_Zc"] <= df["n_supports"]).all()),
               "empty_iff_V_zero": bool(((df["n_contacts_formula"] == 0) == df["V_identically_zero_brute"]).all()) }
    by_cost = df.assign(empty=df["n_contacts_formula"] == 0)
    diag = pd.concat([by_cost.groupby(c)["empty"].mean().rename("empty_fraction").reset_index().rename(columns={c: "level"}).assign(cost=c)
                      for c in ("eps", "eps_prime", "eps0")])[["cost", "level", "empty_fraction"]]
    save_table(histogram_by_cost_triple(cfgs), "exp8_hist_by_cost_triple")
    save_table(seed_sweep(config.EXP8_SWEEP_SEEDS), "exp8_seed_sweep")
    save_table(df, "exp8_configs"), save_table(pd.DataFrame([summary]), "exp8_summary"), save_table(diag, "exp8_empty_by_cost")
    pd.set_option("display.width", 250)
    print(summary); print(diag.to_string())
    print(df[~df["contact_sets_equal"] | (df["max_abs_diff_V"] > config.EXP8_VALUE_TOL)].to_string())


if __name__ == "__main__":
    run()
