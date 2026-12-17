#!/usr/bin/env bash
# Run the coverage series one after another on the GPU. Safe to restart: finished jobs are skipped,
# an interrupted one resumes from prod.cpt (15_run_job.sh). Usage: bash 27_queue_coverage.sh
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
for j in C36 C16 C36_salt C04 C00; do
  if [ -f "$S/runs/$j/prod.gro" ]; then echo "$j: already done"; continue; fi
  echo "$j: start $(date '+%d %b %H:%M')"
  if bash "$S/setup/15_run_job.sh" "$S/runs/$j" 20; then echo "$j: done $(date '+%d %b %H:%M')"
  else echo "$j: FAILED, see its logs"; fi
done
