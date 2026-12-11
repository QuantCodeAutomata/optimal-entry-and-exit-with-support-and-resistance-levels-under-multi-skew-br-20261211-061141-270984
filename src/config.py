"""All experiment parameters (paper Appendix B and the experiment descriptions)."""

# ---------------------------------------------------------------- model (Appendix B)
R = 0.05  # discount rate r, per unit time (Appendix B)
MU = 0.01  # drift mu of the price, per unit time (Appendix B)
SIGMA2 = 0.04  # variance sigma^2 of the price, per unit time (Appendix B)
LEVEL_L = 1.0  # reference level L used in the one- and two-level studies (Appendix B)

# ---------------------------------------------------------------- brute-force grid
GRID_N_PAPER = 400_000  # grid points, "up to 4e5" geometrically spaced (Appendix B)
GRID_N_RUN = 400_000  # grid points used in the runs; equal to the paper value
GRID_X_MIN = 0.05  # lower end of the price grid (the paper does not specify it)
GRID_X_MAX = 20.0  # upper end of the price grid (the paper does not specify it)
BAND_TOL = 1e-9  # relative gap eta - h above which a grid point is in a band (not specified in the paper)

# ---------------------------------------------------------------- exp_1 (Lemma 2.12)
EXP1_LEVELS = (1.0, 1.5)  # two levels z_1 < z_2 (the paper does not specify them)
EXP1_ABS_BETA = 0.5  # |beta_z| at both levels (the paper does not specify it)
EXP1_SIGN_PATTERNS = ((1, 1), (1, -1), (-1, 1), (-1, -1))  # sign configurations (Appendix B)
EXP1_FD_STEPS = (4e-3, 2e-3, 1e-3)  # relative y-steps of the one-sided stencils (not specified in the paper)
EXP1_SLOPE_GRID_N = 1_000_000  # x-grid points per level-free stretch for the monotone-slope check
EXP1_X_MIN = 0.3  # lower end of the stretch grid
EXP1_X_MAX = 4.0  # upper end of the stretch grid

# ---------------------------------------------------------------- exp_2 (Theorem 3.1)
EXP2_N_CONFIGS = 261  # number of random three-level configurations (Appendix B)
EXP2_N_LEVELS = 3  # levels per configuration (Appendix B)
EXP2_LEVEL_RANGE = (0.6, 2.5)  # log-uniform range of the levels (Appendix B)
EXP2_ABS_BETA_RANGE = (0.1, 0.9)  # uniform range of |beta_z| (Appendix B)
EXP2_SEED = 20261211  # RNG seed (not specified in the paper)
EXP2_SMOOTH_FIT_TOL = 5e-3  # tolerance on |v'(x_e) - 1| at band ends off the levels (grid accuracy; not specified)
EXP2_LEVEL_INEQ_TOL = 5e-3  # tolerance on the inequalities (19)/(20) at band ends on levels (not specified)
EXP2_SEEDS_VARIABILITY = (1, 2, 3, 4, 5)  # extra seeds for the sampling-variability study of the histogram

# ---------------------------------------------------------------- exp_3 (Theorem 4.1)
EXP3_TABLE1_BETAS = (0.05, 0.30, 0.60, 0.90)  # coefficients of Table 1
EXP3_PREMIUM_BETAS = tuple(round(0.05 * k, 2) for k in range(1, 20))  # beta = 0.05, ..., 0.95 (Appendix B)
EXP3_RESISTANCE_BETA = -0.3  # coefficient of the single resistance (no-band check)
EXP3_SCALING_LEVELS = (0.5, 2.0, 3.7)  # levels z for the homogeneity check of (22)

# ---------------------------------------------------------------- exp_4 (Theorem 4.5, Prop. 4.6)
EXP4_REGIME_A_CASES = ((0.30, 3.0, (-0.3, -0.6, -0.9)), (0.90, 1.60, (-0.30,)))  # (beta_L, H, beta_H list) Appendix B
EXP4_TABLE2_BETA_L = 0.90  # support coefficient of Table 2
EXP4_TABLE2_H = (1.30, 1.15, 1.10)  # resistance levels of Table 2
EXP4_FIG2_H = 1.15  # resistance level of Fig. 2 and of the transition scan
EXP4_FIG2_BETAS = (-0.20, -0.50)  # beta_H of Fig. 2(b) and 2(c)
EXP4_SCAN_N = 40  # number of beta_H values in the transition scan (Appendix B)
EXP4_BELOW_MARGINS = (0.05, 0.15, 0.4)  # beta_H = beta*_H - margin (regime C) per Table-2 row (not specified)
EXP4_ABOVE_FRACTIONS = (0.25, 0.5, 0.75)  # beta_H = fraction * beta*_H (regime B) per Table-2 row (not specified)

# ---------------------------------------------------------------- exp_5 (Theorem 4.7)
EXP5_H = 1.2  # level of the support above the resistance (Appendix B)
EXP5_BETA_H = 0.9  # support coefficient (Appendix B)
EXP5_BETAS_B = (-0.05, -0.2, -0.3)  # regime B' coefficients (Appendix B)
EXP5_BETAS_C = (-0.35, -0.6, -0.9)  # regime C' coefficients (Appendix B)
EXP5_SCAN_N = 40  # beta_L values of the bijection scan in (beta*_L, 0) (not specified in the paper)
EXP5_REGIME_A_CASE = (1.2, 0.3)  # optional (H, beta_H) with a_2 >= L

# ---------------------------------------------------------------- exp_6 (Theorem 4.8, Remark 4.9)
EXP6_BETA_GRID = (0.3, 0.6, 0.8, 0.9)  # beta_L, beta_H grid of the domination scan (Appendix B)
EXP6_H_RANGE = (1.10, 1.75)  # H range of the domination scan (Appendix B)
EXP6_H_N = 14  # number of H values in the scan (spacing not specified in the paper)
EXP6_SPURIOUS_CASE = (0.60, 0.60, 2.2)  # (beta_L, beta_H, H) of Remark 4.9
EXP6_MERGED_CASE = (0.60, 0.60, 1.5)  # (beta_L, beta_H, H) merged-band example
EXP6_FIG3_BETA = 0.9  # beta_L = beta_H of Fig. 3
EXP6_FIG3_H = (2.60, 2.00)  # separations of Fig. 3
EXP6_DOMINATION_TOL = 1e-9  # V - g >= -tol counts as domination (not specified in the paper)
EXP6_DOMINATION_GRID_N = 20001  # grid points on (a, b) for the domination test

# ---------------------------------------------------------------- exp_7 (Theorem 5.2, no costs)
EXP7_TABLE3_BETA_L = 0.90  # support coefficient of Table 3
EXP7_TABLE3_ROWS = ((1.60, -0.30), (1.15, -0.20), (1.15, -0.50))  # (H, beta_H) of Table 3
EXP7_TABLE4_ROWS = ((3.0, 0.9, 0.9), (3.0, 0.5, 0.9), (1.3, 0.9, 0.3), (2.2, 0.7, 0.8))  # (H, beta_L, beta_H) of Table 4
ENTRY_ZERO_TOL = 1e-12  # |W_c| below this is rounding error of v - g and is treated as 0 (not specified in the paper)

# ---------------------------------------------------------------- exp_8 (Theorem 5.2, costs)
EXP8_N_CONFIGS = 95  # random configurations (Appendix B)
EXP8_N_LEVELS = 3  # levels per configuration (Appendix B)
EXP8_LEVEL_RANGE = EXP2_LEVEL_RANGE  # same sampling scheme as the Theorem 3.1 study (presumed)
EXP8_ABS_BETA_RANGE = EXP2_ABS_BETA_RANGE  # same sampling scheme as the Theorem 3.1 study (presumed)
EXP8_SWEEP_SEEDS = tuple(range(1, 11))  # extra RNG seeds for the contact-set histogram variability (not in the paper)
EXP8_SEED = 8  # RNG seed (not specified in the paper)
EXP8_EPS = (0.0, 0.01, 0.03)  # proportional purchase cost epsilon (Appendix B)
EXP8_EPS_PRIME = (0.0, 0.01)  # proportional sale cost epsilon' (Appendix B)
EXP8_EPS0 = (0.0, 0.01, 0.05)  # fixed purchase cost epsilon_0 (Appendix B)
EXP8_VALUE_TOL = 1e-7  # agreement target between brute-force and node-formula entry values (Appendix B)
