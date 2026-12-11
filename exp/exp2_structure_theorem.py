"""Brute-force validation of the exit-structure theorem (Theorem 3.1) over 261 random three-level configurations."""

import argparse
import time

import pandas as pd

from data.generate_synthetic import random_configs
from src import config
from src.exit_solver import solve_exit
from src.reporting import save_table
from src.structure_check import check_structure


def run_seed(seed: int, n_configs: int, n: int) -> pd.DataFrame:
    rows = []
    cfgs = random_configs(n_configs, config.EXP2_N_LEVELS, config.EXP2_LEVEL_RANGE, config.EXP2_ABS_BETA_RANGE, seed)
    for i, (levels, betas) in enumerate(cfgs):
        res = check_structure(solve_exit(levels, betas, n=n))
        rows.append({"config": i, "seed": seed, **{f"z{j+1}": z for j, z in enumerate(levels)},
                     **{f"beta{j+1}": b for j, b in enumerate(betas)}, **res})
    return pd.DataFrame(rows)


def summarize(df: pd.DataFrame) -> dict:
    hist = df["n_bands"].value_counts().reindex([0, 1, 2, 3], fill_value=0)
    return {
        "seed": int(df["seed"].iloc[0]),
        "n_configs": len(df),
        "bands_0": int(hist[0]), "bands_1": int(hist[1]), "bands_2": int(hist[2]), "bands_3": int(hist[3]),
        "support_in_band_all": bool(df["support_in_band"].all()),
        "band_has_support_all": bool(df["band_has_support"].all()),
        "no_support_no_band_all": bool(df["no_support_no_band"].all()),
        "bounded_bands_all": bool(df["bounded_bands"].all()),
        "ends_on_level": int(df["n_ends_on_level"].sum()),
        "ends_on_support": int(df["n_ends_on_support"].sum()),
        "level_end_inequalities_all_ok": bool(df["level_end_inequalities_ok"].all()),
        "smooth_ends": int(df["n_smooth_ends"].sum()),
        "max_smooth_fit_dev": float(df["max_smooth_fit_dev"].max()),
        "smooth_fit_all_ok": bool(df["smooth_fit_ok"].all()),
    }


def run(full: bool = True, n: int | None = None) -> None:
    n = n or (config.GRID_N_PAPER if full else config.GRID_N_RUN)
    t0 = time.time()
    main = run_seed(config.EXP2_SEED, config.EXP2_N_CONFIGS, n)
    save_table(main, "exp2_configs")
    summaries = [summarize(main)]
    print(summaries[0], f"{time.time() - t0:.0f}s")
    for s in config.EXP2_SEEDS_VARIABILITY:
        summaries.append(summarize(run_seed(s, config.EXP2_N_CONFIGS, n)))
        print(summaries[-1])
    save_table(pd.DataFrame(summaries), "exp2_summary")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true", help="use the paper grid size (4e5 points)")
    run(ap.parse_args().full)
