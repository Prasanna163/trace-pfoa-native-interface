#!/usr/bin/env bash
# Slab-correction check (review of v0.6): rerun production with ewald-geometry = 3dc (Yeh-Berkowitz) for the full monolayer,
# the water reference and the single molecule (asymmetric dipole), restarting from each run's equilibrated nvt.gro/nvt.cpt.
# Compare: Na+ profile, surface tension, head depth, potential profile against the 3d runs. Restart-safe.
# GPU cost on this laptop: about 6 h + 6 h + 2.5 h. Run after the calcium queue (38) finishes.
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
S="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations"
for spec in "C36 20" "C00 20" "M2_trag 10"; do
  set -- $spec; SRC="$S/runs/$1"; J="$S/runs/${1}_3dc"
  if [ -f "$J/prod.gro" ]; then echo "${1}_3dc: already done"; continue; fi
  mkdir -p "$J"; cp "$SRC"/*.itp "$SRC"/topol.top "$SRC"/start.gro "$SRC"/em.gro "$SRC"/nvt.gro "$SRC"/nvt.cpt "$J"/
  if [ ! -f "$J/prod.tpr" ]; then
    sed -e "s/^nsteps .*/nsteps          = $(( $2 * 500000 ))/" "$S/setup/mdp/prod_M2.mdp" > "$J/prod.mdp"
    printf 'ewald-geometry          = 3dc\n' >> "$J/prod.mdp"
    grep -q "^ewald-geometry *= *3dc" "$J/prod.mdp" || { echo "${1}_3dc: mdp edit failed"; continue; }
    (cd "$J" && gmx grompp -f prod.mdp -c nvt.gro -t nvt.cpt -p topol.top -o prod.tpr -maxwarn 1 > grompp_prod.log 2>&1) || { echo "${1}_3dc: grompp failed"; continue; }
  fi
  echo "${1}_3dc: start $(date '+%d %b %H:%M')"
  bash "$S/setup/15_run_job.sh" "$J" "$2" && echo "${1}_3dc: done $(date '+%d %b %H:%M')" || echo "${1}_3dc: FAILED"
done
