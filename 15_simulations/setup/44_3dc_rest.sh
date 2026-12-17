#!/usr/bin/env bash
# Single-molecule (17 + 18) and water-reference analysis for the slab-correction runs. Usage: bash 44_3dc_rest.sh
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
export PYTHONPYCACHEPREFIX="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/pyc" MPLCONFIGDIR="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/mplconfig"
bash "$S/setup/17_extract_job.sh" "$S/runs/M2_trag_3dc"
python "$S/setup/18_analyse_job.py" "$S/runs/M2_trag_3dc" 1
for j in M2_trag M2_trag_3dc; do   # Na+ within 0.35 nm of a carboxylate O, as in the paper
  cd "$S/runs/$j"
  gmx select -s prod.tpr -f prod.xtc -b 1000 -select 'resname PFO and name O O1 and within 0.35 of name NA' -os x_nacontact.xvg -xvg none > /dev/null 2>&1
  awk '{n++; if ($2>0) k++} END {printf "%s Na+ within 0.35 nm of a carboxylate O: %.3f of %d frames\n", "'$j'", k/n, n}' x_nacontact.xvg
done
for j in C00 C00_3dc; do
  cd "$S/runs/$j"
  for w in "5000 20000"; do set -- $w
    echo "#Surf*SurfTen" | gmx energy -f prod.edr -b $1 -e $2 -o /tmp/st.xvg 2>/dev/null | awk -v j=$j '/^#Surf\*SurfTen/ {printf "%s surface tension 5-20 ns: %.1f +/- %.1f mN/m\n", j, $2/20, $3/20}'
  done
done
echo "done $(date '+%H:%M')"
