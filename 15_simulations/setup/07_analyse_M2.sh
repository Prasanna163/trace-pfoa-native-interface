#!/usr/bin/env bash
# Extract what M2 needs from the stopped run: centre-of-mass tracks of the PFOA head (carboxylate),
# tail (carbons C1-C7) and Na+, plus the water density profile along z.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE/../runs/M2_water"
# index file written from the starting structure (same atom order as the run)
awk 'NR>2 && NF>0 {
  line=$0; res=substr(line,6,5); name=substr(line,11,5); gsub(/ /,"",res); gsub(/ /,"",name); idx=NR-2
  if (res=="PFO" && (name=="C"||name=="O"||name=="O1")) head=head" "idx
  if (res=="PFO" && (name ~ /^C[1-7]$/)) tail=tail" "idx
  if (name=="NA") na=na" "idx
  if (line ~ /SOL/) sol=sol" "idx
} END {
  print "[ head ]"; print head; print "[ tail ]"; print tail; print "[ na ]"; print na; print "[ SOL ]"; print sol
}' ../../bench/slab.gro | sed -E 's/(([0-9]+ ){15})/\1\n/g' > idx.ndx
gmx traj -f prod.xtc -s prod.tpr -n idx.ndx -com -ox head_com.xvg -xvg none > traj_head.log 2>&1 <<< "head"
gmx traj -f prod.xtc -s prod.tpr -n idx.ndx -com -ox tail_com.xvg -xvg none > traj_tail.log 2>&1 <<< "tail"
gmx traj -f prod.xtc -s prod.tpr -n idx.ndx -com -ox na_com.xvg -xvg none > traj_na.log 2>&1 <<< "na"
gmx density -f prod.xtc -s prod.tpr -n idx.ndx -d Z -sl 80 -o dens.xvg -xvg none > dens.log 2>&1 <<< "SOL"
echo "done"; grep -v "^[#@]" head_com.xvg | wc -l
