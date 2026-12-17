#!/usr/bin/env bash
# Run the coverage analysis (30, 33, 34, 39) on the calcium runs. Usage: bash 41_calcium_analyse.sh
set -e
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations/setup"
export ION=CA
for j in C04_Ca C36_Ca; do
  echo "== $j $(date '+%H:%M')"
  bash "$S/30_coverage_job.sh" $j
  bash "$S/33_job_report.sh" $j
  bash "$S/34_job_detail.sh" $j > "$S/../runs/$j/detail_numbers.txt"
done
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
mkdir -p "${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/desorb"
bash "$S/39_desorption_check.sh" C04_Ca C36_Ca
echo "done $(date '+%H:%M')"
