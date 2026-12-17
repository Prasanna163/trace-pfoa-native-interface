"""Fit the three mechanisms to transport-measured K_ai(c) for PFOA in 10 mM NaCl.
Data: Lyu et al. 2018 (ES&T 52, 7745), same sand, Sw = 0.68: C0 = 1, 0.1, 0.01 mg/L -> K_ai = 0.0021, 0.0027, 0.004 cm.
Optional 4th point from Brusseau et al. 2021 (R = 3.9 at 1 ug/L, saturation assumed 0.68) -> ~0.0077 cm (TENTATIVE)."""
import numpy as np, sys
from scipy.optimize import least_squares, brentq
sys.argv = [sys.argv[0]]
import importlib.util, os, io, contextlib
spec = importlib.util.spec_from_file_location("ev2", os.path.join(os.path.dirname(os.path.abspath(__file__)), "explore_v2.py"))
# reuse solver without re-running the report
src = open(spec.origin, encoding="utf-8").read().split("# =====================================================================================")[0]
ns = {"__file__": spec.origin}; exec(src, ns)
solve, ions_for = ns["solve"], ns["ions_for"]
Gm = 4e-6; MW = 414.07
def K(c_mgL, K0, sigma0=0.0, B=0.0, na=10.0):
    c = c_mgL / MW
    return solve(c, K0, Gm, ions_for(c, nacl=na), sigma0=sigma0, B=B)[0] / c * 100   # cm
c3 = np.array([1.0, 0.1, 0.01]); k3 = np.array([0.0021, 0.0027, 0.004])
c4 = np.append(c3, 0.001); k4 = np.append(k3, 0.0077)
out = []
def say(s=""): print(s); out.append(s)
say("PFOA, 10 mM NaCl, transport-measured K_ai (cm):  1 mg/L 0.0021 | 0.1 mg/L 0.0027 | 0.01 mg/L 0.0040 | [1 ug/L ~0.0077 tentative]")
sl = np.polyfit(np.log(c3), np.log(k3), 1)[0]
say(f"Empirical: K ~ c^{sl:.2f}  (Freundlich n = {1+sl:.2f}) over 1 mg/L to 10 ug/L; with the tentative 4th point n = {1+np.polyfit(np.log(c4), np.log(k4), 1)[0]:.2f}")
say("So the same group's own transport data are NOT linear below 1 mg/L, contrary to the plateau assumed in the review.")
say()
for label, cc, kk in (("3 points (Lyu 2018 only)", c3, k3), ("4 points (adds tentative 1 ug/L)", c4, k4)):
    say(label)
    say(f"   {'model':34s}{'K0 (cm)':>9s}{'native':>14s}{'rms log err':>12s}   predicted K at " + ", ".join(f"{c:g}" for c in cc) + " mg/L")
    f1 = least_squares(lambda p: np.log([K(c, 10**p[0]) for c in cc]) - np.log(kk), [-4.0])
    pr = [K(c, 10**f1.x[0]) for c in cc]
    say(f"   {'M1 self-charging only':34s}{10**f1.x[0]*100:9.4f}{'-':>14s}{np.sqrt(np.mean(f1.fun**2))/2.303:12.3f}   " + ", ".join(f"{v:.4f}" for v in pr))
    f2 = least_squares(lambda p: np.log([K(c, 10**p[0], sigma0=10**p[1]) for c in cc]) - np.log(kk), [-3.5, -2.0], bounds=([-6, -4], [-1, -0.5]))
    pr = [K(c, 10**f2.x[0], sigma0=10**f2.x[1]) for c in cc]
    say(f"   {'M2 fixed native charge':34s}{10**f2.x[0]*100:9.4f}{10**f2.x[1]:11.4f} C/m2{np.sqrt(np.mean(f2.fun**2))/2.303:9.3f}   " + ", ".join(f"{v:.4f}" for v in pr))
    f3 = least_squares(lambda p: np.log([K(c, 10**p[0], B=10**p[1]) for c in cc]) - np.log(kk), [-3.5, -1.5], bounds=([-6, -4], [-1, 1]))
    pr = [K(c, 10**f3.x[0], B=10**f3.x[1]) for c in cc]
    say(f"   {'M3 regulated native charge':34s}{10**f3.x[0]*100:9.4f}{10**f3.x[1]:11.4f} B  {np.sqrt(np.mean(f3.fun**2))/2.303:9.3f}   " + ", ".join(f"{v:.4f}" for v in pr))
    for nm, kw in (("M2", dict(sigma0=10**f2.x[1])), ("M3", dict(B=10**f3.x[1]))):
        K0 = 10**(f2.x[0] if nm == "M2" else f3.x[0])
        psi = [-25.69 * solve(1e-10, K0, Gm, ions_for(1e-10, nacl=s), **kw)[1] for s in (1.0, 10.0, 100.0)]
        say(f"      {nm}: implied bare-interface potential  1 mM {psi[0]:.0f} mV | 10 mM {psi[1]:.0f} mV | 100 mM {psi[2]:.0f} mV;"
            f"  K at 1 mg/L vs NaCl 1/5/10/100 mM: " + ", ".join(f"{K(1.0, K0, na=s, **kw):.4f}" for s in (1.0, 5.0, 10.0, 100.0)))
    say()
say("Interpretation guide: bubble zeta potentials in 10 mM NaCl near neutral pH are reported around -20 to -30 mV (to verify).")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_fit_lyu2018.txt"), "w", encoding="utf-8").write("\n".join(out))
