#!/usr/bin/env bash
# Build the benchmark system: 1 PFOA- + 1 Na+ in a 5 x 5 x 5 nm TIP4P/2005 slab, 5.5 nm vacuum each side (box z = 16 nm).
# Force field: GAFF2 + AM1-BCC charges for PFOA (antechamber via acpype), TIP4P/2005 water, Joung-Cheatham (TIP4P-Ew) Na+.
# shortcut: Na+ uses the TIP4P-Ew Joung-Cheatham set with TIP4P/2005 water; fine for timing, to be validated before production.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"
W="$HERE/../bench"; mkdir -p "$W" && cd "$W"

# 1. PFOA anion, 3D structure and GAFF2 topology
if [ ! -f pfoa.acpype/pfoa_GMX.itp ]; then
  obabel -:"[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" -O pfoa.mol2 --gen3d -h
  sed -i 's/^UNL\|UNL/PFO/g' pfoa.mol2
  acpype -i pfoa.mol2 -b pfoa -c bcc -n -1 -a gaff2 -o gmx
fi

# 2. one atomtypes block: GAFF2 types from acpype + water + Na
{
  echo "[ atomtypes ]"
  awk '/\[ atomtypes \]/{f=1;next} /^\[/{f=0} f && !/^;/ && NF' pfoa.acpype/pfoa_GMX.itp
  echo "OW_t5  8  16.000  0.0  A  0.315890  0.774900"
  echo "HW_t5  1   1.008  0.0  A  0.0       0.0"
  echo "MW_t5  0   0.000  0.0  D  0.0       0.0"
  echo "Na_jc  11 22.990  0.0  A  0.218450  0.704700"
} > ff_types.itp
awk '/\[ atomtypes \]/{f=1;next} /^\[/{f=0} !f' pfoa.acpype/pfoa_GMX.itp > pfoa.itp
cat > na.itp <<'EOF'
[ moleculetype ]
NA  1
[ atoms ]
1  Na_jc  1  NA  NA  1  1.0  22.990
EOF
cp "$HERE/tip4p2005.itp" .

# 3. coordinates: PFOA near the top face, Na in the water, fill with 4-site water, then open the vacuum gaps
cat > na_one.gro <<'EOF'
Na
1
    1NA      NA    1   0.000   0.000   0.000
   1.0 1.0 1.0
EOF
gmx -quiet editconf -f pfoa.acpype/pfoa_GMX.gro -o pfoa_box.gro -box 5 5 5 -center 2.5 2.5 3.8 >/dev/null 2>&1
gmx -quiet insert-molecules -f pfoa_box.gro -ci na_one.gro -nmol 1 -o solute.gro >/dev/null 2>&1
gmx -quiet solvate -cp solute.gro -cs tip4p.gro -o water_box.gro 2>&1 | grep -i "SOL" | tail -1
NW=$(awk 'NR>2 && $2=="OW"' slab.gro | wc -l)
gmx -quiet editconf -f water_box.gro -o slab.gro -box 5 5 16 -center 2.5 2.5 8.0 >/dev/null 2>&1

cat > topol.top <<EOF
[ defaults ]
; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ   (GAFF2)
1        2         yes       0.5     0.8333
#include "ff_types.itp"
#include "pfoa.itp"
#include "tip4p2005.itp"
#include "na.itp"
[ system ]
PFOA + Na in a TIP4P/2005 slab
[ molecules ]
pfoa  1
NA    1
SOL   $NW
EOF
echo "built: $(tail -n +2 slab.gro | head -1) particles, $NW waters"
