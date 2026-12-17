#!/usr/bin/env bash
# Fluorocarbon backbone dihedrals C1-C2-C3-C4 ... C4-C5-C6-C7 (PFOA atoms 4,7,...,22). QM gives a helix, default GAFF2 a planar zigzag (Trag & Zahn 2019).
# Usage: bash 24_backbone_twist.sh <job>
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
cd "$1"
printf "[ backbone ]\n4 7 10 13\n7 10 13 16\n10 13 16 19\n13 16 19 22\n" > bb.ndx
echo 0 | gmx angle -f prod.xtc -n bb.ndx -type dihedral -all -ov bb_t.xvg -od bb_dist.xvg -b 1000 -xvg none > x_bb.log 2>&1
python -I - <<'PY'
import numpy as np
d = np.loadtxt("bb_t.xvg")[:, 2:]          # columns: time, average, then each dihedral
a = np.abs(d)
print(f"|C-C-C-C| mean {a.mean():.1f} deg, median {np.median(a):.1f}; per dihedral " + " ".join(f"{x:.1f}" for x in a.mean(0)) + f"; fraction within 10 deg of 180: {(a > 170).mean():.2f}")
PY
