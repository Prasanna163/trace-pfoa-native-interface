#!/usr/bin/env bash
# Set the water count in topol.top from the coordinate file itself (waters = OW atoms).
cd "$(dirname "$0")/../bench"
NW=$(awk 'NR>2 && $2=="OW"' slab.gro | wc -l)
echo "waters in slab.gro: $NW"
sed -i "s/^SOL .*/SOL   $NW/" topol.top
tail -3 topol.top
