#!/usr/bin/env bash
# Files for VMD: the full M2 system (all atoms), molecules made whole and centred, every 100 ps,
# plus a matching starting structure (.gro). In VMD: load the .gro, then load the .xtc into it.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE/../runs/M2_water"
gmx trjconv -f prod.xtc -s prod.tpr -o M2_vmd.xtc -dt 100 -pbc mol -center -ur compact > vmd_xtc.log 2>&1 <<< $'System\nSystem'
gmx trjconv -f M2_vmd.xtc -s prod.tpr -o M2_vmd_start.gro -dump 0 > vmd_gro.log 2>&1 <<< "System"
ls -la M2_vmd.xtc M2_vmd_start.gro | awk '{print $5, $9}'
