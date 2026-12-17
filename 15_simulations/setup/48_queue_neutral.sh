#!/usr/bin/env bash
# Neutral-PFOA equation-of-state series (fix_combinations, 17 Dec 2026). Highest coverages first: they set the Frumkin a.
# 10 ns production each (first 2 ns discarded in analysis), same mdp and flags as the C-series. Restart-safe.
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
echo "started $(date '+%d %b %H:%M')"
for j in N36 N49 N25 N16 N09; do
  if [ -f "$S/runs/$j/prod.gro" ]; then echo "$j: already done"; continue; fi
  echo "$j: start $(date '+%d %b %H:%M')"
  if bash "$S/setup/15_run_job.sh" "$S/runs/$j" 10; then echo "$j: done $(date '+%d %b %H:%M')"
  else echo "$j: FAILED, see its logs"; fi
done
echo "queue finished $(date '+%d %b %H:%M')"
