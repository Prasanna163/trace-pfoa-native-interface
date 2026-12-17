#!/usr/bin/env bash
# Extra detail for one coverage job: head RDF/coordination, Na contact lifetimes, lateral motion, chain twist, drift.
# Usage: bash 34_job_detail.sh <job> [ns to discard]
set -e
ION="${ION:-NA}"; export ION  # counter-ion residue name: NA (default) or CA
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
export PYTHONPYCACHEPREFIX="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/pyc"
SKIP="${2:-5}"; B=$((SKIP*1000))
for j in "$1" M2_trag; do
  b=$B; s=$ION; [ "$j" = M2_trag ] && { b=1000; s=NA; }
  cd "$S/runs/$j"
  gmx rdf -f prod.xtc -s prod.tpr -b $b -dt 20 -ref 'resname PFO and name O O1' -sel "name $s" 'name OW' -o det_rdf.xvg -cn det_cn.xvg -xvg none -rmax 1.2 > x_rdf.log 2>&1
done
cd "$S/runs/$1"
gmx trjconv -f prod.xtc -s prod.tpr -n cov.ndx -pbc nojump -b $B -o det_sel.gro > x_det.log 2>&1 <<< "SEL"
python - <<'PY' > det_bb.ndx
n = sum(1 for l in open("start.gro").read().splitlines()[2:-1] if l[5:10].strip() == "PFO") // 25
assert all(l[5:10].strip() == "PFO" for l in open("start.gro").read().splitlines()[2:2 + 25 * n])
print("[ backbone ]")
for m in range(n):
    for q in ((4, 7, 10, 13), (7, 10, 13, 16), (10, 13, 16, 19), (13, 16, 19, 22)):
        print(*[a + 25 * m for a in q])
PY
gmx angle -f prod.xtc -n det_bb.ndx -type dihedral -all -ov det_bb.xvg -od det_bbd.xvg -b $B -xvg none > x_bb.log 2>&1 <<< "0"
for term in Temperature Potential; do echo $term | gmx energy -f prod.edr -b $B -o det_e.xvg > x_e.log 2>&1; grep -E "^$term " x_e.log; done
python "$S/setup/34_job_detail.py" . ../M2_trag
rm -f det_sel.gro det_bb.xvg det_e.xvg
