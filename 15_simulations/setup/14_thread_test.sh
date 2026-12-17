#!/usr/bin/env bash
# Time mdrun thread settings on the LJ-PME benchmark system (20 ps each). Prints ns/day per setting.
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
cd "$(dirname "$0")/../bench"
i=0
for opt in "" "-ntmpi 1 -ntomp 8 -pin on" "-ntmpi 1 -ntomp 12 -pin on" "-ntmpi 1 -ntomp 16 -pin on" "-ntmpi 2 -ntomp 8 -npme 1 -pin on"; do
  i=$((i+1))
  gmx mdrun -s bench_B.tpr -deffnm tt$i -nsteps 10000 -nb gpu -noconfout -resethway $opt > /dev/null 2>&1
  echo "setting [$opt]: $(grep -h '^Performance:' tt$i.log | awk '{print $2}') ns/day"
done
rm -f tt*.log tt*.edr tt*.xtc tt*.cpt
