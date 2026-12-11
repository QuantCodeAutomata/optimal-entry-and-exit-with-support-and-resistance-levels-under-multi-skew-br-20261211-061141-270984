# Guide for coding agents

Implements the numerical study of J. Maeda, "Optimal Entry and Exit with Support and Resistance Levels under
Multi-Skew Brownian Motion" (arXiv:2609.35063v2): exit and entry problems for a geometric multi-skew Brownian
motion, solved by brute-force least concave majorants and by closed-form band systems.

## Layout
- `src/` flat library modules; `src/config.py` holds every parameter as a module-level variable with its source.
- `data/generate_synthetic.py` is the only data code (synthetic random configurations; no market data is used).
- `exp/exp1_*.py` ... `exp/exp8_*.py` experiment scripts, run from the repository root as `python -m exp.<name>`.
- `tests/` pytest tests; `results/` aggregate CSV tables, static PNG figures and `RESULTS.md`.

## Commands
- Setup: `pip install -r requirements.txt`
- Tests: `python -m pytest -m "not market_data"` (no test needs market data or API keys)
- Experiments: see README.md; `python -m exp.exp2_structure_theorem --full` uses the paper grid (4e5 points).
  `./reproduce.sh` runs the tests and all experiments.

## Conventions
- Parameters only in `src/config.py`; experiments call `src/` functions with their existing signatures.
- Data only through `data/`; there is no market data, so no API keys are required.
- Never commit time series or `.html` plots; `results/` holds only aggregate tables (rows indexed by configuration
  or parameter, never by date) and `.png` figures.
- After a rerun, the experiment commands overwrite the files in `results/`; the numbers and verdicts in
  `results/RESULTS.md` must be checked against the new files and updated by hand.
