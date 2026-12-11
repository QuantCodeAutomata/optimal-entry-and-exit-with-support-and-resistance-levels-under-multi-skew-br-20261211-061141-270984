"""Integration tests of the experiment workflows on reduced grids (synthetic data only)."""

import numpy as np
import pytest

from data.generate_synthetic import random_configs
from exp.exp2_structure_theorem import run_seed, summarize
from exp.exp7_entry_no_costs import table3, table4
from exp.exp8_entry_costs import check_config, cost_combinations
from src import config
from src.entry_solver import cost_premium, node_formula, premium_at_nodes, solve_entry_brute
from src.exit_solver import solve_exit
from src.structure_check import check_structure


def test_random_configs_follow_sampling_scheme():
    cfgs = random_configs(200, 3, config.EXP2_LEVEL_RANGE, config.EXP2_ABS_BETA_RANGE, 0)
    lv = np.array([c[0] for c in cfgs])
    bt = np.array([c[1] for c in cfgs])
    assert lv.min() >= 0.6 and lv.max() <= 2.5 and np.all(np.diff(lv, axis=1) >= 0)
    assert np.abs(bt).min() >= 0.1 and np.abs(bt).max() <= 0.9
    assert (bt > 0).any() and (bt < 0).any()


def test_structure_theorem_on_reduced_sample():
    s = summarize(run_seed(3, 25, 40_000))
    for key in ("support_in_band_all", "band_has_support_all", "no_support_no_band_all", "bounded_bands_all",
                "level_end_inequalities_all_ok", "smooth_fit_all_ok"):
        assert s[key], key
    assert s["ends_on_support"] == 0


def test_all_resistances_gives_no_band_and_v_equals_g():
    sol = solve_exit([0.8, 1.5, 2.0], [-0.3, -0.6, -0.2], n=20_000)
    assert sol.bands == [] and np.allclose(sol.v, sol.x, rtol=1e-9)


def test_exit_value_dominates_payoff_and_single_support_band():
    sol = solve_exit([1.0], [0.3], n=100_000)
    assert np.all(sol.v >= sol.x * (1 - 1e-9))
    band = sol.bands[0]
    assert band["lo"] == pytest.approx(0.856907, abs=2e-4) and band["hi"] == pytest.approx(1.154180, abs=2e-4)


def test_entry_costs_formula_matches_brute_force_and_adds_no_points():
    cfgs = random_configs(8, 3, config.EXP8_LEVEL_RANGE, config.EXP8_ABS_BETA_RANGE, 5)
    combos = cost_combinations()
    assert len(combos) == 18
    for i, (lv, bt) in enumerate(cfgs):
        row = check_config(i, lv, bt, combos[(5 * i) % 18])
        assert row["contact_sets_equal"] and row["contacts_subset_of_Zc"]
        assert row["max_abs_diff_V"] <= config.EXP8_VALUE_TOL
        assert row["n_Zc"] <= row["n_supports"]


def test_cost_premium_and_high_cost_blocks_entry():
    assert cost_premium(1.2, 1.0, 0.0, 0.0, 0.0) == pytest.approx(0.2)
    sol = solve_exit([1.0], [0.9], n=20_000)
    W = premium_at_nodes(sol, np.array([1.0]), 0.0, 0.0, 0.5)
    assert W[0] < 0
    V, contacts = node_formula(sol.f, sol.x, np.array([1.0]), W)
    assert np.all(V == 0) and len(contacts) == 0
    assert np.all(solve_entry_brute(sol, 0.0, 0.0, 0.5).V == 0)


def test_table3_and_table4_values():
    t3 = table3()
    assert t3["W_L_analytic"].to_numpy() == pytest.approx([0.182971, 0.137656, 0.109221], abs=2e-6)
    assert (t3["max_abs_diff_V_brute_vs_cor53"] < 1e-8).all()
    t4 = table4()
    assert t4["W_L"].to_numpy() == pytest.approx([0.18297, 0.06028, 0.25435, 0.11463], abs=1e-5)
    assert t4["W_H"].to_numpy() == pytest.approx([0.54891, 0.54891, 0.10058, 0.32380], abs=1e-5)
    assert t4["rule_matches_brute"].all() and t4["entry_subset_of_supports"].all()
