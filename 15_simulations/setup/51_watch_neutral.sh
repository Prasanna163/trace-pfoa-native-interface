#!/usr/bin/env bash
# Wait for the neutral queue, extract tensions, fit the EOS (restarted watcher, 17 Dec)
L="${PFAS_ROOT}/15_simulations/runs/neutral_queue.log"
until grep -q "queue finished" "$L"; do sleep 600; done
cat "$L"
wsl -e bash -lc "cd '${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations/setup'; for j in N36 N49 N25 N16 N09; do bash 30_coverage_job.sh \$j 2 > ../runs/\$j/x_eos_job.log 2>&1; echo \$j exit \$?; cat ../runs/\$j/surften.txt; done"
cd "${PFAS_ROOT}/15_simulations/setup" && PYTHONPYCACHEPREFIX="${PFAS_ROOT}/_scratch/pyc" python 50_neutral_eos.py
