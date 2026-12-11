# Results: Optimal Entry and Exit with Support and Resistance Levels under Multi-Skew Brownian Motion

Paper: Jun Maeda, *Optimal Entry and Exit with Support and Resistance Levels under Multi-Skew Brownian Motion*,
arXiv:2609.35063v2 [q-fin.MF], December 2026.

All experiments are synthetic (r = 0.05, mu = 0.01, sigma^2 = 0.04, L = 1), exactly as in the paper's Appendix B;
no market data and no API are used. Roots: alpha_1 = -1.350781, alpha_2 = 1.850781. Every number below comes from
a file saved in `results/` by the final run (`./reproduce.sh`). The brute-force solver uses a geometric grid of
4e5 points on [0.05, 20] with the levels inserted as grid points (`python -m exp.exp2_structure_theorem --full`
uses the same paper grid size).

Verdicts: reproduced = within 10% of the paper's value (or inside its stated range/precision) with the same sign and
the qualitative claim holding; not reproduced = a difference of more than 50% or a failing qualitative claim;
otherwise partially reproduced.

## Kink-lemma verification: slope jumps of the transformed payoff at levels (Lemma 2.12)

Source: `exp1_summary.csv`, `exp1_jumps.csv`, `exp1_stretches.csv`. Levels z = (1.0, 1.5), |beta| = 0.5, all four
sign patterns (the paper does not give its levels).

| Metric | Paper | Here | Verdict |
|---|---|---|---|
| Jump (16) vs one-sided finite differences (max relative error, Richardson) | agrees to six digits | 1.8e-11 | reproduced |
| Slope formula (17) vs g_hat' (max relative error) | - | 9.3e-16 | reproduced |
| Slope of g_hat decreasing between levels | yes | True | reproduced |
| Jump upward at supports, downward at resistances | yes | True in all four configurations | reproduced |
| Formula (15) vs differenced slopes (max relative error) | - | 4.1e-9 | reproduced |
| Crossing matrix: continuity and transmission condition (max violation) | - | 3.3e-14 | reproduced |

## Brute-force validation of the exit-structure theorem (Theorem 3.1) over 261 random three-level configurations

Source: `exp2_summary.csv` (one row per seed), `exp2_configs.csv` (per-configuration checks for the main seed
20261211). The paper does not give its seed; seeds 1-5 show sampling variability.

All structural claims hold in every configuration for every seed: each support lies in a band, each band contains a
support, no support means no band, bands are bounded, smooth fit at every non-level band end (max deviation
1.5e-5, to grid accuracy), and every band end on a level is a resistance satisfying (19) or (20): verdict
**reproduced**.

| Metric | Paper | Here (main seed) | Here (seeds 1-5) | Verdict |
|---|---|---|---|---|
| 0 bands | 28 | 39 | 23-43 (mean of 6 seeds 32.2) | partially reproduced |
| 1 band | 169 | 150 | 160-182 | partially reproduced |
| 2 bands | 60 | 68 | 51-65 | partially reproduced |
| 3 bands | 4 | 4 | 0-2 | reproduced |
| Band ends on a level | 119 | 94 | 78-92 | partially reproduced |
| All level ends on resistances | yes | yes (0 on supports) | yes | reproduced |

The histogram differences are within the sampling variability across seeds (the paper's counts are one
realization). The count of band ends on a level is below the paper's 119 in every seed (78-94); counting ends
within a relative tolerance of a level (1e-4 to 1e-2, tested at one seed on a coarser grid) gave 92-98 and did not
close the gap. The cause was not identified.

## Single-level exit problem: the band system (22), premium monotonicity (Lemma 4.2) and inversion (Theorem 4.3)

Source: `exp3_table1.csv`, `exp3_premium.csv`, `exp3_scaling.csv`, `exp3_summary.csv`.

| Metric | Paper | Here | Verdict |
|---|---|---|---|
| Table 1 band, beta = 0.05 | (0.975163, 1.025150) | (0.975163, 1.025150) | reproduced |
| Table 1 band, beta = 0.30 | (0.856907, 1.154180) | (0.856907, 1.154180) | reproduced |
| Table 1 band, beta = 0.60 | (0.731329, 1.311287) | (0.731329, 1.311287) | reproduced |
| Table 1 band, beta = 0.90 | (0.625261, 1.465402) | (0.625261, 1.465402) | reproduced |
| Widths | 0.049987, 0.297273, 0.579958, 0.840141 | 0.049987, 0.297273, 0.579958, 0.840141 | reproduced |
| Brute-force band vs (22), max abs difference | grid accuracy | 8.9e-6 | reproduced |
| w(0.05) | 6.3e-4 | 6.25e-4 | reproduced |
| w(0.95) | 0.202 | 0.2020 | reproduced |
| w strictly increasing over beta = 0.05, ..., 0.95 | yes | True | reproduced |
| Inversion (24) of (0.856907, 1.154180) | (1.000000, 0.300000) | (1.000000, 0.300000) | reproduced |
| Scaling of the band with z (max relative difference) | - | 1.2e-14 | reproduced |
| Single resistance (beta = -0.3): no band, v = g | yes | no band, max abs(v - g) = 3.6e-15 | reproduced |

## A support below a resistance: corner candidates, the threshold β*_H, and the three regimes of Theorem 4.5

Source: `exp4_table2.csv`, `exp4_cases.csv`, `exp4_scan.csv`, `exp4_summary.csv`, `exp4_fig2.png`. The 40 beta_H
values of the scan are beta*_H + (0 - beta*_H) k/41, k = 1..40; the regime-C margins below the threshold are
0.05, 0.15 and 0.4 (the paper does not specify them).

| Metric | Paper | Here | Verdict |
|---|---|---|---|
| Regime A, beta_L = 0.30, H = 3.0, beta_H in {-0.3, -0.6, -0.9} | (0.85690699, 1.15417976) | (0.85690699, 1.15417976) in all three | reproduced |
| Regime A, beta_L = 0.90, H = 1.60 | (0.6253, 1.4654) | (0.6253, 1.4654) | reproduced |
| Table 2, H = 1.30 (a_H, V'_H, beta*_H) | (0.640912, 0.739447, -0.1498) | (0.640912, 0.739447, -0.1498) | reproduced |
| Table 2, H = 1.15 | (0.700309, 0.436581, -0.3922) | (0.700309, 0.436581, -0.3922) | reproduced |
| Table 2, H = 1.10 | (0.740293, 0.320458, -0.5146) | (0.740293, 0.320458, -0.5146) | reproduced |
| Regime B, H = 1.15, beta_H = -0.20 | about (0.6683, 1.3422) | (0.668254, 1.342229) | reproduced |
| Regime C, H = 1.15, beta_H = -0.50 | (0.7003, 1.15), v'(H-) = 0.436581 | (0.700309, 1.15), v'(H-) = 0.436581 | reproduced |
| Brute force vs analytic bands, all cases and scan (max abs difference) | grid accuracy | 1.0e-5 | reproduced |
| Scan: b strictly increasing, a strictly decreasing, within (H, b_1) and (a_1, a_H) | yes | True; b in [1.1627, 1.4605], a in [0.6271, 0.7001] | reproduced |
| Regime C band identical for all beta_H below beta*_H | yes | True (max gap of v' to V'_H 2.7e-12, all < 1) | reproduced |

## A support above a resistance: the stop-loss threshold β*_L of Theorem 4.7

Source: `exp5_thresholds.csv`, `exp5_cases.csv`, `exp5_scan.csv`, `exp5_summary.csv`.

| Metric | Paper | Here | Verdict |
|---|---|---|---|
| H-band (a_2, b_2) | (0.750313, 1.758482) | (0.750313, 1.758482) | reproduced |
| b_L, V'_L, beta*_L | 1.748663, 1.907686, -0.31217 | 1.748663, 1.907686, -0.31217 | reproduced |
| Regime B', beta_L = -0.05, -0.2, -0.3 | (0.7793, 1.7562), (0.8892, 1.7504), (0.9867, 1.7487) | (0.7793, 1.7562), (0.8892, 1.7504), (0.9867, 1.7487) | reproduced |
| Regime C', beta_L = -0.35, -0.6, -0.9 | band (1, 1.748663), v'(L+) = 1.907686 | band (1, 1.748663), v'(L+) = 1.907686 | reproduced |
| a(beta_L) strictly decreasing from L to a_2 on (beta*_L, 0) | yes | True | reproduced |
| Regime A' (H = 1.2, beta_H = 0.3) | (1.0283, 1.3850) | (1.028288, 1.385016) | reproduced |
| Brute force vs analytic (max abs difference) | grid accuracy | 1.3e-5 | reproduced |

## Two supports: critical separation H_c, merged bands, and the spurious root of (27) (Theorem 4.8, Remark 4.9)

Source: `exp6_critical_separation.csv`, `exp6_cases.csv`, `exp6_spurious.csv`, `exp6_scan.csv`,
`exp6_summary.csv`, `exp6_fig3.png`. The scan covers all 16 pairs of {0.3, 0.6, 0.8, 0.9}^2 with 224 points in
total (14 values of H per pair, equally spaced on [1.10, 1.75]; 203 points with H < H_c and 21 with H > H_c).

| Metric | Paper | Here | Verdict |
|---|---|---|---|
| H_c, beta = 0.60 | 1.79301900 | 1.79301900 | reproduced |
| H_c, beta = 0.9 | 2.344 | 2.343665 | reproduced |
| beta = 0.60 at H = H_c, bands | (0.731329, 1.311287), (1.311287, 2.351162) | same | reproduced |
| beta = 0.60, H = 1.5, merged band | (0.6428, 2.0090) | (0.6428, 2.0090) | reproduced |
| beta = 0.60, H = 2.2, bands | (0.7313, 1.3113), (1.6089, 2.8848) | same | reproduced |
| Spurious root of (27) at H = 2.2 | (0.94180949, 2.84376715), residual about 2e-12 | (0.94180949, 2.84376715), residual 9e-16 | reproduced |
| Deficit of the spurious candidate | 0.1360 at x = 1.4346 | 0.13597 at x = 1.4346 | reproduced |
| beta = 0.9, H = 2.60 | (0.625, 1.465), (1.626, 3.810) | (0.6253, 1.4654), (1.6257, 3.8100) | reproduced |
| beta = 0.9, H = 2.00 | (0.547, 2.939) | (0.5472, 2.9392) | reproduced |
| (27)-candidate dominates g iff H <= H_c (scan) | yes | True, 0 mismatches in 224 points | reproduced |
| Brute force has a single band iff H < H_c | yes | True | reproduced |

The residual of the spurious root is smaller than the paper's value because the root is polished to machine
precision; both are at rounding level. For H > H_c, 17 of the 21 scan points have an admissible root of (27)
(a < L < H < b), all failing domination, and 4 have none.

## Entry without transaction costs: buying sets for one and two supports (Theorem 5.2, Corollaries 5.3 and 5.4)

Source: `exp7_table3.csv`, `exp7_table4.csv`, `exp7_summary.csv`.

| Metric | Paper | Here | Verdict |
|---|---|---|---|
| Table 3, W(L) for regimes A/B/C | 0.182971, 0.137656, 0.109221 | 0.182971, 0.137656, 0.109221 | reproduced |
| Entry region at the three one-support rows | {1} | {1} | reproduced |
| Brute-force entry value vs Corollary 5.3 (max abs difference) | within 3e-10 | 6.0e-11 | reproduced |
| Table 4 row (3.0, 0.9, 0.9) | W = (0.18297, 0.54891), rho = 0.3333, window [0.2794, 36.91], {1, 3} | same | reproduced |
| Table 4 row (3.0, 0.5, 0.9) | W = (0.06028, 0.54891), rho = 0.1098, [0.2091, 36.91], {3} | same | reproduced |
| Table 4 row (1.3, 0.9, 0.3) | W = (0.25435, 0.10058), rho = 2.5287, [0.8934, 1.718], {1} | same | reproduced |
| Table 4 row (2.2, 0.7, 0.8) | W = (0.11463, 0.32380), rho = 0.3540, [0.4135, 11.91], {2.2} | same | reproduced |
| Window rule agrees with the brute-force contact set in every row; all three outcomes occur | yes | True | reproduced |
| Brute force vs closed form, max abs difference of V (Table 4) | - | 4.3e-11 | reproduced |
| Entry set contained in the supports | yes | True | reproduced |

## Entry with proportional and fixed transaction costs over 95 random three-level configurations (Theorem 5.2)

Source: `exp8_summary.csv`, `exp8_configs.csv`, `exp8_empty_by_cost.csv`, `exp8_hist_by_cost_triple.csv`,
`exp8_seed_sweep.csv`. Setup: levels and skews sampled as in the Theorem 3.1 study (the paper does not restate the
scheme for this test; it is presumed identical), seed 8; the 18 cost combinations are cycled over the 95
configurations (the paper does not say how costs were paired).

| Metric | Paper | Here | Verdict |
|---|---|---|---|
| Brute-force vs node-formula entry value (max abs difference) | within 1e-7 | 5.0e-16 | reproduced |
| Contact sets of brute force and formula equal | yes | True in all 95 | reproduced |
| Contact set subset of Z_c, subset of Z_+; V_c > W_c off contacts; V_c = 0 iff Z_c empty | yes | True in all 95 | reproduced |
| Empty contact set | 16 | 40 | not reproduced |
| One contact point | 44 | 40 | reproduced |
| Two contact points | 31 | 12 | not reproduced |
| Three contact points | 4 | 3 | partially reproduced |

The structural claims and the 1e-7 agreement hold. The distribution of contact-set sizes does not match. It depends
strongly on how costs are paired with configurations: running all 95 configurations at each of the 18 cost
combinations (`exp8_hist_by_cost_triple.csv`) gives empty/one/two/three counts of 18/51/23/3 at zero costs and
60/27/6/2 at the highest costs, so the paper's 16/44/31/4 lies near the zero-cost end. The paper's pairing is not
given, and a seed sweep over 10 seeds with cycled costs (`exp8_seed_sweep.csv`) gives 21-40 empty and 7-21 two-point
cases. The pairing used in the paper was not identified, so the cause of the gap is not established.

## Deviations from the paper

- Data: the paper's study is synthetic; no market data is used, so there is no source difference.
- Random studies (Theorem 3.1 and the cost study): the paper gives no RNG seed, so the paper's realization of
  random configurations cannot be reproduced; seeds 20261211 (Theorem 3.1) and 8 (costs) are used and the
  variability over further seeds is reported.
- Grid: geometric grid of 4e5 points on [0.05, 20] with the levels inserted as grid points; the paper states only
  "up to 4e5" points and does not give the range. Band tolerance 1e-9 (relative) and smooth-fit/level-end tolerances
  5e-3 are not specified in the paper.
- Lemma 2.12 check: levels 1.0 and 1.5 with |beta| = 0.5 chosen by us (the paper does not give them); the "six
  digits" criterion is evaluated as a maximum relative error.
- Theorem 4.5 scan: the 40 values of beta_H and the regime-C margins are our choice (the paper does not give them).
- Cost study: the cost combinations are cycled over the 95 configurations; the paper does not state the pairing.
  The contact-set distribution differs from the paper's (see above); the cause was not identified.
- Band ends on levels in the Theorem 3.1 study: 78-94 here against 119 in the paper in every seed tried; the cause
  was not identified (tolerance-based counting was tested and did not close the gap).

## Not reproduced

- The paper's exact random realizations (band-count histogram 28/169/60/4, 119 level ends, cost-study histogram
  16/44/31/4), since the paper does not state its seeds or its cost pairing; only distributions over our seeds are
  reported.
- The authors' scripts are said to be available from the author; no link is given in the paper, so they were not
  used.
