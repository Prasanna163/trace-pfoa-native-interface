#!/usr/bin/env bash
# Extract analysis inputs from a finished (or running) job: COM tracks of PFOA head/tail, density profiles
# of water and (if present) Na+ and Cl-. Usage: bash 17_extract_job.sh <job folder>
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
cd "$1"
# index from the job's own start.gro, fixed gro columns (res 6-10, name 11-15)
awk 'NR>2 && length($0)>40 {
  res=substr($0,6,5); name=substr($0,11,5); gsub(/ /,"",res); gsub(/ /,"",name); i=NR-2
  if (res=="PFO" && (name=="C"||name=="O"||name=="O1")) head=head" "i
  if (res=="PFO" && name ~ /^C[1-7]$/) tail=tail" "i
  if (res=="SOL") sol=sol" "i
  if (res=="NA") na=na" "i
  if (res=="CL") cl=cl" "i
} END {
  print "[ head ]"; print head; print "[ tail ]"; print tail; print "[ SOL ]"; print sol
  print "[ NA ]"; print na; if (cl!="") { print "[ CL ]"; print cl }
}' start.gro | sed -E 's/(([0-9]+ ){15})/\1\n/g' > idx.ndx
gmx traj -f prod.xtc -s prod.tpr -n idx.ndx -com -ox head_com.xvg -xvg none > x_head.log 2>&1 <<< "head"
gmx traj -f prod.xtc -s prod.tpr -n idx.ndx -com -ox tail_com.xvg -xvg none > x_tail.log 2>&1 <<< "tail"
gmx density -f prod.xtc -s prod.tpr -n idx.ndx -d Z -sl 160 -o dens_SOL.xvg -xvg none > x_dsol.log 2>&1 <<< "SOL"
gmx density -f prod.xtc -s prod.tpr -n idx.ndx -d Z -sl 160 -dens number -o dens_NA.xvg -xvg none > x_dna.log 2>&1 <<< "NA"
grep -q "\[ CL \]" idx.ndx && gmx density -f prod.xtc -s prod.tpr -n idx.ndx -d Z -sl 160 -dens number -o dens_CL.xvg -xvg none > x_dcl.log 2>&1 <<< "CL"
echo "frames: $(wc -l < head_com.xvg)"
