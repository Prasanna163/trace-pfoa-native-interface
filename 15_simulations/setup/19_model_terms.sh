#!/usr/bin/env bash
# Na+ contact with the PFOA head (Picture B test) and image term at the MD head depth. Usage: bash 19_model_terms.sh
source ~/miniforge3/etc/profile.d/conda.sh && conda activate md
R="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/15_simulations/runs"
for j in M2_surface M2_salt; do
  cd "$R/$j"
  gmx mindist -f prod.xtc -s prod.tpr -n idx.ndx -od mind_NA.xvg -xvg none -b 1000 > x_mind.log 2>&1 <<< $'head\nNA'
done
export MPLCONFIGDIR="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/mpl" PYTHONPYCACHEPREFIX="${PFAS_ROOT:?set PFAS_ROOT to the repository root}/_scratch/pyc"
python - "$R" <<'PY'
import sys, numpy as np
R = sys.argv[1]; lB = 0.715
for j in ("M2_surface", "M2_salt"):
    d = np.loadtxt(f"{R}/{j}/mind_NA.xvg")[:, 1]
    c = d < 0.35                      # Na-O contact shell (first RDF minimum ~0.32-0.35 nm)
    runs = np.diff(np.flatnonzero(np.diff(np.r_[0, c.astype(int), 0])))[::2]
    print(f"{j}: Na within 0.35 nm of head in {c.mean():.1%} of frames; contact episodes {len(runs)}, mean {runs.mean()*10 if len(runs) else 0:.0f} ps; median min distance {np.median(d):.2f} nm")
H = np.loadtxt(f"{R}/M2_surface/head_com.xvg"); t = H[:, 0] / 1000
import re
# depths from the water run, recomputed with its Gibbs surfaces
zlo, zhi = 5.52, 10.46; z = H[t >= 1, 3]; mid = 0.5 * (zlo + zhi)
dep = np.clip(np.where(z > mid, zhi - z, z - zlo), 1e-3, None)
def g(k, zz): return lB / (4 * zz) * (1 - np.exp(-2 * k * zz))
print("salt  kappa^-1  e^g(z->0)  e^g(z=0.3)  <e^g> over MD depths   e^-kz at 0.3 nm")
for cM in (0.001, 0.01, 0.1):
    k = np.sqrt(cM) / 0.304
    print(f"{cM*1000:5.0f} mM  {1/k:5.2f} nm   {np.exp(lB*k/2):.3f}      {np.exp(g(k,0.3)):.3f}       {np.mean(np.exp(g(k,dep))):.3f}               {np.exp(-k*0.3):.2f}")
PY
