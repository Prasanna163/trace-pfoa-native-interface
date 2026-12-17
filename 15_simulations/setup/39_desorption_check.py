"""Fraction of PFOA heads deeper than 1 nm inside the nearer water Gibbs surface (from 39_desorption_check.sh output).
Run: python 39_desorption_check.py   (Windows python; reads E:/.../_scratch/desorb)"""
import sys
import numpy as np
D = "${PFAS_ROOT}/_scratch/desorb/"
for j in sys.argv[1:] or ["C04", "C16", "C36", "C36_salt"]:
    a = np.loadtxt(D + j + "_all.xvg", comments=("@", "#")); t = a[:, 0] / 1000; z = a[:, 1:]
    d = np.loadtxt(D + j + "_ow.xvg", comments=("@", "#")); x, rho = d[:, 0], d[:, 1]
    above = x[rho > np.median(rho[(x > 7) & (x < 9)]) / 2]; lo, hi = above.min(), above.max()
    depth = np.minimum(z - lo, hi - z); deep = depth > 1.0; w = t >= 5
    assert z.shape[1] in (8, 32, 72)
    print(j, "Gibbs", round(lo, 2), round(hi, 2), "| heads ever >1 nm:", int(deep.any(0).sum()),
          "| head-frames >1 nm, 5-20 ns: %.2f%%" % (100 * deep[w].mean()), "| max depth %.2f nm" % depth.max())
