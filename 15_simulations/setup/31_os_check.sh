#!/usr/bin/env bash
# Onsager-Samaras check: ion-free layer in M2_salt (5 time blocks) and what it would do to the model. Usage: bash 31_os_check.sh
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
R="${PFAS_ROOT:?set PFAS_ROOT to the repository root}"; T="$R/_scratch/os"; mkdir -p "$T"; export PYTHONPYCACHEPREFIX="$R/_scratch/pyc"
cd "$R/15_simulations/runs/M2_salt"
for i in 0 1 2 3 4; do
  b=$((1000 + 1800 * i)); e=$((b + 1800))
  for ion in NA CL; do
    gmx density -f prod.xtc -s prod.tpr -n idx.ndx -d Z -sl 160 -dens number -b $b -e $e -o "$T/${ion}_$i.xvg" -xvg none > "$T/x.log" 2>&1 <<< "$ion"
  done
done
python "$R/15_simulations/setup/31_os_check.py" "$T" "$R/15_simulations/runs/M2_salt" | tee "$R/15_simulations/runs/M2_salt/os_check.txt"
