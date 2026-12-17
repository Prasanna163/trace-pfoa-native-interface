#!/usr/bin/env bash
# Rewrite the slab through GROMACS so every line has proper fixed-width columns, then count what GROMACS sees.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
cd "$(dirname "$0")/../bench"
gmx check -f water_box.gro 2>&1 | grep -iE "atoms|Atoms|residues|error" | head -4
gmx editconf -f water_box.gro -o slab.gro -box 5 5 16 -center 2.5 2.5 8.0 > /dev/null 2>&1
gmx check -f slab.gro 2>&1 | grep -iE "atoms|residues|error|warn" | head -4
NW=$(gmx check -f slab.gro 2>&1 | grep -c "" >/dev/null; awk 'NR>2 && $2=="OW" || NR>2 && $3=="OW"' slab.gro | wc -l)
echo "waters after rewrite: $NW"
