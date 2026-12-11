#!/usr/bin/env bash
# Runs the tests and all experiments; results are written to results/.
set -e
python -m pytest -q
for e in exp1_kink_lemma exp2_structure_theorem exp3_single_level exp4_support_below_resistance \
         exp5_support_above_resistance exp6_two_supports exp7_entry_no_costs exp8_entry_costs; do
  python -m exp.$e
done
