#!/usr/bin/env bash
# Run one job folder end to end: minimise -> 200 ps NVT (LJ-PME) -> production (LJ-PME).
# Usage: bash 15_run_job.sh <job folder> <production ns>
# Needs start.gro + topol.top (+ itps) in the job folder. Re-running resumes production from prod.cpt.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"; M="$HERE/mdp"
JOB="$1"; NS="$2"; cd "$JOB"
RUN="-nb gpu -ntmpi 1 -ntomp 8 -pin on"          # fastest on this laptop: 91 ns/day (14_thread_test.sh)
STEPS=$(( NS * 500000 ))
if [ ! -f em.gro ]; then
  gmx grompp -f "$M/em.mdp" -c start.gro -p topol.top -o em.tpr -maxwarn 1 > grompp_em.log 2>&1
  gmx mdrun -deffnm em $RUN > em.out 2>&1
fi
if [ ! -f nvt.gro ]; then
  sed -e 's/^nsteps .*/nsteps          = 100000/' -e 's/^vdwtype .*/vdwtype         = PME/' -e '/vdw-modifier/d' "$M/nvt.mdp" > nvt.mdp
  gmx grompp -f nvt.mdp -c em.gro -p topol.top -o nvt.tpr -maxwarn 1 > grompp_nvt.log 2>&1
  gmx mdrun -deffnm nvt $RUN > nvt.out 2>&1
fi
if [ ! -f prod.tpr ]; then
  sed -e "s/^nsteps .*/nsteps          = $STEPS/" "$M/prod_M2.mdp" > prod.mdp
  gmx grompp -f prod.mdp -c nvt.gro -t nvt.cpt -p topol.top -o prod.tpr -maxwarn 1 > grompp_prod.log 2>&1
fi
if [ -f prod.cpt ]; then CPI="-cpi prod.cpt -append"; else CPI=""; fi
gmx mdrun -deffnm prod $RUN -cpt 15 $CPI > prod.out 2>&1
echo "$(basename "$JOB"): $(grep -h '^Performance:' prod.log | tail -1)"
