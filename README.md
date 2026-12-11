# Optimal Entry and Exit with Support and Resistance Levels under Multi-Skew Brownian Motion

Replication of the numerical study (Appendix B and the worked examples) of Jun Maeda, *Optimal Entry and Exit
with Support and Resistance Levels under Multi-Skew Brownian Motion*, arXiv:2609.35063v2 [q-fin.MF], December 2026.

The paper solves optimal exit (seller) and entry (buyer) problems for a geometric multi-skew Brownian motion
with support (beta > 0) and resistance (beta < 0) levels. The solution is read off the least concave majorant of
the payoff in the Dayanik-Karatzas coordinate y = F(x) = psi_r(x)/phi_r(x). This repository implements the
model, a brute-force majorant solver (Appendix B), the closed-form band systems (22) and (27), the entry node
formula (31)-(32), and eight numerical checks. All parameters are r = 0.05, mu = 0.01, sigma^2 = 0.04.
All experiments are synthetic (the paper uses no market data), so no API keys are needed.

## Layout

- `src/` library modules: `model.py` (roots, crossing matrices, psi_r, phi_r, Wronskian, F, g_hat), `hull.py`
  (upper convex hull), `exit_solver.py` (brute-force exit value and band extraction), `entry_solver.py`
  (brute-force and node-formula entry value), `single_level.py` (system (22), inversion (24)), `two_level.py`
  (corner candidates, system (27), critical separation), `kink.py` (Lemma 2.12 check), `structure_check.py`
  (Theorem 3.1 checks), `reporting.py`, `config.py` (all parameters).
- `data/generate_synthetic.py`: random three-level configurations.
- `exp/`: one script per experiment; `tests/`: pytest tests; `results/`: tables, figures and `RESULTS.md`.

## Usage

```
pip install -r requirements.txt
python -m pytest -m "not market_data"
python -m exp.exp1_kink_lemma                # Lemma 2.12 (kink of g_hat)
python -m exp.exp2_structure_theorem --full  # Theorem 3.1, 261 random configurations, 4e5-point grid
python -m exp.exp3_single_level              # Table 1, Lemma 4.2, Theorem 4.3
python -m exp.exp4_support_below_resistance  # Table 2, Fig 2, Theorem 4.5, Proposition 4.6
python -m exp.exp5_support_above_resistance  # Theorem 4.7
python -m exp.exp6_two_supports              # Theorem 4.8, Remark 4.9, Fig 3
python -m exp.exp7_entry_no_costs            # Tables 3 and 4
python -m exp.exp8_entry_costs               # Theorem 5.2 with costs, 95 configurations
./reproduce.sh                               # tests and all experiments
```

Experiments write aggregate tables and static figures to `results/`; `results/RESULTS.md` holds the comparison
with the paper.
