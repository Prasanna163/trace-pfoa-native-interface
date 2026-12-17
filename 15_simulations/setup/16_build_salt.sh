#!/usr/bin/env bash
# Build M2_salt: same surface-placed PFOA start + 37 NaCl pairs = 0.5 M in the 4112-water slab (genion -conc would count the vacuum).
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$HERE/../runs/M2_surface"; DST="$HERE/../runs/M2_salt"
mkdir -p "$DST"; cd "$DST"
cp "$SRC/start.gro" start_nosalt.gro
cp "$SRC/topol.top" "$SRC/ff_types.itp" "$SRC/pfoa.itp" "$SRC/tip4p2005.itp" "$SRC/na.itp" "$SRC/cl.itp" .
gmx grompp -f "$HERE/mdp/em.mdp" -c start_nosalt.gro -p topol.top -o ions.tpr -maxwarn 1 > grompp_ions.log 2>&1
echo SOL | gmx genion -s ions.tpr -o start.gro -p topol.top -pname NA -nname CL -np 37 -nn 37 > genion.log 2>&1
grep -E "Will try to add|Replacing" genion.log | head -3
tail -5 topol.top
