#!/usr/bin/env bash
# Start or resume the M2 production run (150 ns, LJ-PME). Safe to run again after a crash or reboot:
# it resumes from prod.cpt (checkpoint every 15 min) and appends to the existing outputs.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"
JOB="$HERE/../runs/M2_water"; mkdir -p "$JOB"; cd "$JOB"
cp "$HERE/../bench/topol.top" "$HERE/../bench/ff_types.itp" "$HERE/../bench/pfoa.itp" "$HERE/../bench/tip4p2005.itp" "$HERE/../bench/na.itp" .
if [ ! -f prod.tpr ]; then
  gmx grompp -f "$HERE/mdp/prod_M2.mdp" -c "$HERE/../bench/nvt.gro" -t "$HERE/../bench/nvt.cpt" -p topol.top -o prod.tpr -maxwarn 1 > grompp.log 2>&1
fi
if [ -f prod.cpt ]; then
  echo "resuming from checkpoint"
  gmx mdrun -deffnm prod -nb gpu -cpt 15 -cpi prod.cpt -append > mdrun.out 2>&1
else
  gmx mdrun -deffnm prod -nb gpu -cpt 15 > mdrun.out 2>&1
fi
echo "mdrun finished with exit $?"
