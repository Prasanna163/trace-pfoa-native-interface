#!/usr/bin/env bash
# Export the M2 trajectory (PFOA, Na+ and water oxygens, every 100 ps, centred and made whole) to a gro file for the GIF.
set -e
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE/../runs/M2_water"
# group: all PFOA atoms, Na+, and water oxygens only (keeps the file small)
awk 'NR>2 && NF>0 {
  line=$0; idx=NR-2
  if (line ~ /PFO/ || line ~ /NA/ || (line ~ /SOL/ && line ~ /OW/)) sel=sel" "idx
} END { print "[ gif ]"; print sel }' ../../bench/slab.gro | sed -E 's/(([0-9]+ ){15})/\1\n/g' > gif.ndx
gmx trjconv -f prod.xtc -s prod.tpr -n gif.ndx -o gif_frames.gro -dt 100 -pbc mol -center -ur compact > trjconv_gif.log 2>&1 <<< $'gif\ngif'
echo "frames: $(grep -c 'Step\|t=' gif_frames.gro 2>/dev/null || true)"; grep -c "^ *[0-9]*PFO\|^ *[0-9]*NA" gif_frames.gro | head -1
