#!/usr/bin/env bash
# Head excursions: z of every PFOA carboxyl C over prod.xtc and the water (OW) density, written to _scratch/desorb; then run 39_desorption_check.py
R="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations/runs"; T="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/desorb"; cd "$T"
for j in ${@:-C04 C16 C36 C36_salt}; do
  gmx select -s "$R/$j/prod.tpr" -select "resname PFO and name C" -on "${j}_all.ndx" > /dev/null 2>&1
  echo 0 | gmx traj -s "$R/$j/prod.tpr" -f "$R/$j/prod.xtc" -n "${j}_all.ndx" -ox "${j}_all.xvg" -nox -noy > /dev/null 2>&1
  gmx select -s "$R/$j/prod.tpr" -select "resname SOL and name OW" -on "${j}_ow.ndx" > /dev/null 2>&1
  echo 0 | gmx density -s "$R/$j/prod.tpr" -f "$R/$j/prod.xtc" -n "${j}_ow.ndx" -b 5000 -sl 320 -o "${j}_ow.xvg" > /dev/null 2>&1
  echo "$j $(grep -vc '^[@#]' ${j}_all.xvg) frames"
done
