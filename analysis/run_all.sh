#!/bin/sh
# Run every Python script, after the R pipeline (Rscript run_all.R --bootstrap).
# Usage, from the repository root:  sh analysis/run_all.sh [WORKERS]
# Writes to results/, over the copies the paper uses; git diff shows any change.
# About eight minutes on four cores, most of it bootstrap refits.
set -e
cd "$(dirname "$0")/.."
W=${1:-4}
export OPENBLAS_NUM_THREADS=1
PY=${PYTHON:-python3}

echo "== Introduction: growth figures"
$PY analysis/intro_growth_figures.py .

echo "== Figure 1, Section 5, Section 6.4, Table 5"
$PY analysis/run_matched_validation.py . results --draws 399 --workers "$W"
$PY analysis/plot_matched_validation.py results/full_block8.csv output/fig_common_control.pdf

echo "== Table S2.1, Figure S2.2: three repricing rates"
for o in est 0.35 0.16; do
  $PY analysis/run_omega_variants.py . results --omega "$o" --workers "$W"
done
$PY analysis/plot_omega_variants.py results output/fig_heldout_omega.png

echo "== Sections 6.2 and 6.4: terminal-date check (re-estimates the 399 five-city draws twice, about 3 minutes)"
$PY analysis/terminal_date_check.py . results --workers "$W"

echo "== Online Appendices S2-S3: subsets, window controls, Sydney hedonic index"
$PY analysis/run_sensitivity.py . results

echo "== Section 4.3, Online Appendix S5: APRA instruments"
cd analysis/apra
for s in lpiv common event ext ext2 common3 placebo; do
  echo "-- $s"; $PY "$s.py"
done
