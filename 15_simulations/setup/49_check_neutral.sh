#!/usr/bin/env bash
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
for j in N09 N16 N25 N36 N49; do cd "$S/runs/$j"
  if gmx grompp -f "$S/setup/mdp/em.mdp" -c start.gro -p topol.top -o check.tpr -maxwarn 0 > grompp_check.log 2>&1; then echo "$j grompp clean"
  else echo "$j grompp FAIL"; grep -A6 -E 'WARNING|ERROR|Fatal' grompp_check.log | head -20; fi
done
