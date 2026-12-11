"""Synthetic configurations for the experiments: random multi-level skew configurations (paper Appendix B)."""

import numpy as np


def random_configs(
    n_configs: int,
    n_levels: int,
    level_range: tuple[float, float],
    abs_beta_range: tuple[float, float],
    seed: int,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Levels log-uniform on level_range (sorted), |beta| uniform on abs_beta_range, independent random signs."""
    rng = np.random.default_rng(seed)
    lo, hi = np.log(level_range[0]), np.log(level_range[1])
    out = []
    for _ in range(n_configs):
        levels = np.sort(np.exp(rng.uniform(lo, hi, size=n_levels)))
        mags = rng.uniform(abs_beta_range[0], abs_beta_range[1], size=n_levels)
        signs = rng.choice([-1.0, 1.0], size=n_levels)
        out.append((levels, mags * signs))
    return out
