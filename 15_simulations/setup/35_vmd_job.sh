#!/usr/bin/env bash
# VMD files for one job: whole molecules, every 100 ps, plus a matching start structure. Usage: bash 35_vmd_job.sh <job>
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
cd "${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations/runs/$1"
gmx trjconv -f prod.xtc -s prod.tpr -o "$1_vmd.xtc" -dt 100 -pbc mol > x_vmd.log 2>&1 <<< "System"
gmx trjconv -f "$1_vmd.xtc" -s prod.tpr -o "$1_vmd.gro" -dump 0 > x_vmd_gro.log 2>&1 <<< "System"
sed -n 2p "$1_vmd.gro"; grep -E "Last frame" x_vmd.log | tail -n 1; ls -la "$1_vmd".* | awk '{print $5, $9}'
