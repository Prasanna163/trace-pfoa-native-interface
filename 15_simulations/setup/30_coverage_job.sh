#!/usr/bin/env bash
# Extract and analyse one coverage job. Usage: bash 30_coverage_job.sh <job name> [ns to discard, default 5] [frame spacing ps, default 20]
set -e
ION="${ION:-NA}"; export ION  # counter-ion residue name: NA (default) or CA
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
export PYTHONPYCACHEPREFIX="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/pyc"
SKIP="${2:-5}"; DT="${3:-20}"; B=$(python -c "print(int($SKIP*1000))")
cd "$S/runs/$1"
awk -v ion="$ION" 'NR>2 && length($0)>40 { res=substr($0,6,5); gsub(/ /,"",res); i=NR-2
  if (res=="SOL") sol=sol" "i; else if (res=="PFO"||res==ion) sel=sel" "i }
  END { print "[ SOL ]"; print sol; if (sel!="") { print "[ SEL ]"; print sel } }' start.gro | sed -E 's/(([0-9]+ ){15})/\1\n/g' > cov.ndx
gmx density -f prod.xtc -s prod.tpr -n cov.ndx -d Z -sl 160 -b $B -o cov_dens.xvg -xvg none > x_dsol.log 2>&1 <<< "SOL"
rm -f sel.gro
if grep -q "^pfoa" topol.top; then
  gmx trjconv -f prod.xtc -s prod.tpr -n cov.ndx -pbc mol -b $B -dt $DT -o sel.gro > x_sel.log 2>&1 <<< "SEL"
fi
echo "#Surf*SurfTen" | gmx energy -f prod.edr -b $B -o surften.xvg > x_st.log 2>&1
awk '/^#Surf\*SurfTen/ {print $2, $3}' x_st.log > surften.txt
python "$S/setup/29_coverage_analyse.py" . "$SKIP"
rm -f sel.gro
