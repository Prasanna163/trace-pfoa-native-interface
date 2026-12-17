#!/usr/bin/env bash
# Coverage analysis (30, 33, 34, 39) for one slab-correction run. Usage: bash 43_3dc_analyse.sh <job, e.g. C36_3dc>
set -e
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations/setup"
export ION=NA
bash "$S/30_coverage_job.sh" "$1"
bash "$S/33_job_report.sh" "$1"
bash "$S/34_job_detail.sh" "$1" > "$S/../runs/$1/detail_numbers.txt"
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
mkdir -p "${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/desorb"
bash "$S/39_desorption_check.sh" "$1"
echo "done $(date '+%H:%M')"
