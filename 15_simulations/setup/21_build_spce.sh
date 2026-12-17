#!/usr/bin/env bash
# Force-field check: same start as M2_surface, but SPC/E water instead of TIP4P/2005 (MW sites dropped; SETTLE + EM restore SPC/E geometry).
# shortcut: tests water-model sensitivity only; the fluorocarbon torsions (Träg & Zahn 2019) stay default GAFF2 until that paper's parameters are in hand.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
R="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations/runs"; S="$R/M2_surface"; J="$R/M2_spce"
mkdir -p "$J" && cd "$J"
cp "$S/pfoa.itp" "$S/na.itp" "$S/cl.itp" .
grep -v "_t5" "$S/ff_types.itp" > ff_types.itp
printf "OW_spc  8  16.000  0.0  A  0.316557  0.650194\nHW_spc  1   1.008  0.0  A  0.0       0.0\n" >> ff_types.itp
cat > spce.itp <<'ITP'
; SPC/E water (Berendsen, Grigera & Straatsma 1987), rigid via SETTLE
[ moleculetype ]
SOL  2
[ atoms ]
1  OW_spc  1  SOL  OW   1  -0.8476  16.00000
2  HW_spc  1  SOL  HW1  1   0.4238   1.00800
3  HW_spc  1  SOL  HW2  1   0.4238   1.00800
[ settles ]
1  1  0.1  0.16330
[ exclusions ]
1 2 3
2 1 3
3 1 2
ITP
awk 'NR==1{print;next} NR==2{n=$1;next} {l[NR]=$0; last=NR}
     END{c=0; for(i=3;i<last;i++){ if(!(substr(l[i],6,5)~/SOL/ && substr(l[i],11,5)~/MW/)) {out[++c]=l[i]} }
         print c; for(i=1;i<=c;i++) print out[i]; print l[last]}' "$S/start.gro" > start.gro
NW=$(awk 'NR>2 && substr($0,6,5)~/SOL/ && substr($0,11,5)~/OW/' start.gro | wc -l)
sed -e 's/tip4p2005.itp/spce.itp/' -e 's/TIP4P\/2005/SPC\/E/' -e "s/^SOL .*/SOL   $NW/" "$S/topol.top" > topol.top
gmx grompp -f "${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations/setup/mdp/em.mdp" -c start.gro -p topol.top -o check.tpr -maxwarn 0 > grompp_check.log 2>&1 && echo "grompp clean" || grep -A3 -i "warning\|error" grompp_check.log | head -20
echo "waters $NW; atoms $(sed -n 2p start.gro)"
