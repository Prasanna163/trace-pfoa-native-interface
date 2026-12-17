#!/usr/bin/env bash
# Build and run the two calcium counter-ion systems (C04_Ca, C36_Ca), 20 ns each, one after the other. Restart-safe.
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
export PYTHONPYCACHEPREFIX="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/pyc"
for spec in "C04_Ca 4" "C36_Ca 36"; do
  set -- $spec
  if [ -f "$S/runs/$1/prod.gro" ]; then echo "$1: already done"; continue; fi
  if [ ! -f "$S/runs/$1/start.gro" ]; then python "$S/setup/26_build_coverage.py" "$1" "$2" 0 ca || { echo "$1: BUILD FAILED"; continue; }; fi
  echo "$1: start $(date '+%d %b %H:%M')"
  if bash "$S/setup/15_run_job.sh" "$S/runs/$1" 20; then echo "$1: done $(date '+%d %b %H:%M')"; else echo "$1: FAILED, see its logs"; fi
done
