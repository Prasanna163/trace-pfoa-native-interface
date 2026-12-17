#!/usr/bin/env bash
# Validation: 1 ns of setting A and 1 ns of setting B from the same equilibrated start (nvt.cpt).
# Compares water density profile and surface tension. Setting A is ~28x faster, so it runs first.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"; M="$HERE/mdp"; cd "$HERE/../bench"
for case in A B; do
  sed -e 's/nsteps          = 50000/nsteps          = 500000/' -e 's/gen-vel         = yes/gen-vel         = no/' \
      -e 's/nstxout-compressed = 5000/nstxout-compressed = 2500/' -e 's/nstenergy       = 500/nstenergy       = 250/' "$M/nvt.mdp" > val_$case.mdp
  [ $case = B ] && sed -i 's/^vdwtype .*/vdwtype         = PME/; /vdw-modifier/d' val_$case.mdp
  gmx -quiet grompp -f val_$case.mdp -c nvt.gro -t nvt.cpt -p topol.top -o val_$case.tpr -maxwarn 1 > /dev/null 2>&1
  gmx -quiet mdrun -deffnm val_$case -nb gpu -noconfout > /dev/null 2>&1
  echo "finished $case"
done
