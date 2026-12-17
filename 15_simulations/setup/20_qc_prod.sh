#!/usr/bin/env bash
# Production QC: mean temperature, potential, conserved-energy drift. Usage: bash 20_qc_prod.sh <job>
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
cd "$1"
printf "Temperature\nPotential\nConserved-En.\n0\n" | gmx energy -f prod.edr -b 1000 -o qc.xvg > qc.log 2>&1
grep -E "^(Temperature|Potential|Conserved)" qc.log
grep -c "LINCS WARNING\|SETTLE" prod.log || true
