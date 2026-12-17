#!/usr/bin/env bash
# List ion parameters shipped with GROMACS force fields (source for Cl- in the salt run).
T="${CONDA_PREFIX:?activate the md environment}/share/gromacs/top"
ls "$T" | grep '\.ff$' | tr '\n' ' '; echo
grep -rliE 'joung|cheatham' "$T"/*.ff/ 2>/dev/null | head -5
for f in amber14sb.ff amber99sb-ildn.ff; do
  [ -d "$T/$f" ] || continue
  echo "== $f/ffnonbonded.itp"; grep -E '^ *(Cl|Na|CL|NA)[ \t]' "$T/$f/ffnonbonded.itp" | head -4
  echo "== $f/ions.itp (head)"; sed -n '1,12p' "$T/$f/ions.itp" 2>/dev/null
done
