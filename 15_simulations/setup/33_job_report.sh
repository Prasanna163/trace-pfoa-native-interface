#!/usr/bin/env bash
# Animation + figure for one coverage job (run 30_coverage_job.sh first). Usage: bash 33_job_report.sh <job> [ns to discard]
set -e
ION="${ION:-NA}"; export ION  # counter-ion residue name: NA (default) or CA
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
export PYTHONPYCACHEPREFIX="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/pyc"
export MPLCONFIGDIR="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/mplconfig"
cd "$S/runs/$1"
gmx trjconv -f prod.xtc -s prod.tpr -n cov.ndx -pbc mol -dt 20 -o rep_sel.gro > x_rep.log 2>&1 <<< "SEL"
awk -v ion="$ION" 'NR>2 && length($0)>40 { if ($0 ~ ("PFO|" ion) || ($0 ~ /SOL/ && $0 ~ /OW/)) s=s" "(NR-2) } END { print "[ GIF ]"; print s }' start.gro \
  | sed -E 's/(([0-9]+ ){15})/\1\n/g' > rep.ndx
gmx trjconv -f prod.xtc -s prod.tpr -n rep.ndx -pbc mol -dt 100 -o rep_gif.gro > x_rep_gif.log 2>&1 <<< "GIF"
python "$S/setup/33_job_report.py" . "$S/figures" "${2:-5}"
rm -f rep_sel.gro rep_gif.gro
