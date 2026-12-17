#!/usr/bin/env bash
# Minimise, equilibrate 100 ps, then time two production settings for ~10 min total.
#   A: PME electrostatics + plain LJ cut-off 1.2 nm (fastest, LJ tail missing at the interface)
#   B: PME electrostatics + LJ-PME (what the M1-M3 protocol asks for)
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"; M="$HERE/mdp"; cd "$HERE/../bench"
gmx -quiet grompp -f "$M/em.mdp" -c slab.gro -p topol.top -o em.tpr -maxwarn 1 >/dev/null 2>grompp_em.log || { tail -30 grompp_em.log; exit 1; }
gmx -quiet mdrun -deffnm em -nb gpu >/dev/null 2>&1
gmx -quiet grompp -f "$M/nvt.mdp" -c em.gro -p topol.top -o nvt.tpr -maxwarn 1 >/dev/null 2>grompp_nvt.log || { tail -30 grompp_nvt.log; exit 1; }
gmx -quiet mdrun -deffnm nvt -nb gpu >/dev/null 2>&1
for case in A B; do
  sed -e 's/nsteps          = 50000/nsteps          = 25000/' -e 's/gen-vel         = yes/gen-vel         = no/' "$M/nvt.mdp" > bench_$case.mdp
  [ $case = B ] && sed -i 's/^vdwtype .*/vdwtype         = PME/; /vdw-modifier/d' bench_$case.mdp
  gmx -quiet grompp -f bench_$case.mdp -c nvt.gro -t nvt.cpt -p topol.top -o bench_$case.tpr -maxwarn 1 >/dev/null 2>&1
  gmx -quiet mdrun -deffnm bench_$case -nb gpu -resethway -noconfout >/dev/null 2>&1 || echo "case $case failed on this GPU setting"
  echo "case $case: $(grep -E '^Performance:' bench_$case.log | awk '{print $2" ns/day"}')   $(grep -m1 -E 'PME tasks will do|on the GPU|Using 1 GPU' bench_$case.log | head -1)"
done
nvidia-smi --query-gpu=temperature.gpu,power.draw --format=csv,noheader
