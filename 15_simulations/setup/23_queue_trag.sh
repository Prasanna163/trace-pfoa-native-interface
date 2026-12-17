#!/usr/bin/env bash
# Check the Trag & Zahn topology with grompp, wait until no mdrun is on the GPU, then run M2_trag for 10 ns.
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"; J="$S/runs/M2_trag"
cd "$J" && gmx grompp -f "$S/setup/mdp/em.mdp" -c start.gro -p topol.top -o check.tpr -maxwarn 0 > grompp_check.log 2>&1 || { echo "grompp failed"; tail -20 grompp_check.log; exit 1; }
echo "grompp clean; waiting for GPU"
while pgrep -f "gmx mdrun" > /dev/null; do sleep 60; done
bash "$S/setup/15_run_job.sh" "$J" 10
