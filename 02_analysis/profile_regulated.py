"""Profile the bubble-fit chi2 over fixed heterogeneity m and Stern capacitance C_S (other parameters refitted).
Diagnoses whether regulated_interface.py's variants collapsed to F1 because the data prefer it or because fits failed.
Run: python profile_regulated.py -> results_profile_regulated.txt"""
import os, sys, traceback
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read()
exec(src.split('say("=" * 100)')[0])
OUT = []
def say(s=""):
    print(s, flush=True); OUT.append(s)

def refit(fixed, starts):
    free = [i for i, n in enumerate(NAMES) if n not in fixed]
    best, nfail = None, 0
    for x0 in starts:
        x0 = np.array(x0, float)
        for n, v in fixed.items():
            x0[NAMES.index(n)] = v
        def f(xf):
            x = x0.copy(); x[free] = xf; return resid_all(x)
        try:
            s = least_squares(f, np.clip(x0[free], LB[free] + 1e-6, UB[free] - 1e-6), bounds=(LB[free], UB[free]))
        except Exception as e:
            nfail += 1; err = repr(e)[:120]; continue
        if best is None or s.cost < best[1]:
            x = x0.copy(); x[free] = s.x; best = (x, s.cost)
    return best, nfail

S = [[-7.4, 8.5, 0.5, 3.3, 1.0, 4.0, -3.5], [-6.0, 6.0, 0.5, 3.3, 1.0, 4.0, -4.5], [-5.0, 4.0, 0.0, 3.0, 1.0, 4.0, -4.5]]
say("Profile over m (no Stern):  m, chi2, Ns/nm2, logKOH, logKH, logKCa, bgCreux uM, failures")
for m in (1.0, 0.8, 0.6, 0.45, 0.33, 0.25):
    b, nf = refit({"m": m, "lCS": 4.0}, S)
    if b is None:
        say(f"  m {m}: all {nf} starts failed"); continue
    x = b[0]; say(f"  m {m:4.2f}  chi2 {2*b[1]:7.1f}  Ns {10**x[0]*6.022e5:.4f}  KOH {x[1]:.2f}  KH {x[2]:.2f}  KCa {x[3]:.2f}  bg {10**x[6]*1e6:.0f}  fail {nf}")
    r = resid_all(x, split=True)
    say("        rms " + "  ".join(f"{k} {np.sqrt(np.mean(np.array(v)**2))*(3 if k in ('Ca shifts','iep') else 4):.1f}" for k, v in r.items()))
say("Profile over C_S (m = 1):")
for lcs in (1.0, 0.5, 0.0, -0.5, -1.0):
    b, nf = refit({"m": 1.0, "lCS": lcs}, S)
    if b is None:
        say(f"  C_S {10**lcs}: all {nf} starts failed"); continue
    x = b[0]; say(f"  C_S {10**lcs:5.2f} F/m2  chi2 {2*b[1]:7.1f}  Ns {10**x[0]*6.022e5:.4f}  KOH {x[1]:.2f}  KCa {x[3]:.2f}  fail {nf}")
open(os.path.join(HERE, "results_profile_regulated.txt"), "w", encoding="utf-8").write("\n".join(OUT))
