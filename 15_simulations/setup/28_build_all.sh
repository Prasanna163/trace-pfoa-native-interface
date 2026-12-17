#!/usr/bin/env bash
# Build the coverage series and check every topology with grompp (no warnings allowed).
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
export PYTHONPYCACHEPREFIX="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/pyc"
cd "$S/setup"
for a in "C36 36 0" "C16 16 0" "C36_salt 36 0.5" "C04 4 0" "C00 0 0"; do python 26_build_coverage.py $a; done
for j in C36 C16 C36_salt C04 C00; do
  cd "$S/runs/$j"
  if gmx grompp -f "$S/setup/mdp/em.mdp" -c start.gro -p topol.top -o check.tpr -maxwarn 0 > grompp_check.log 2>&1; then echo "$j grompp clean"
  else echo "$j grompp FAIL"; grep -A6 -E 'WARNING|ERROR|Fatal' grompp_check.log | head -30; fi
done
