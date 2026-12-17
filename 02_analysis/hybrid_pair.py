"""
Hybrid picture: native charge (C) + a weak counter-ion pairing term (a linear, B-like contribution).
   K_i(anion) = K0 [ e^(-phi) + beta * c_Na ]     (the R-Na pair is neutral: it does not feel the potential)
Interface: CR members E1 (Creux) and E4 (all labs) from interface_ensemble.py logic (refit here, no PFAS data).
Fit K0 and beta on Lyu's six transport points (2 parameters), compare AICc with C alone (1 parameter), then predict
Li 2021 NaCl ratios blind (pH 5.6). Ca not tested (pair constant for Ca unknown).
For a cationic PFAS the analogue would pair with Cl-, so in a hybrid world the cation's salt response is
e^(+phi) + beta' c_Cl: the registered cation prediction becomes less certain. Reported for beta' = beta.
Run: python hybrid_pair.py -> results_hybrid_pair.txt
"""
import os
import numpy as np
from scipy.optimize import least_squares, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


def calib(sets):
    def r(xf):
        x = np.array([xf[0], xf[1], xf[2], xf[3], 1.0, 4.0, xf[4]])
        p, bgC = unpack(x)
        out = []
        if "creux" in sets:
            for pH, rows in CREUX.items():
                out += [(zeta(pH, p, nacl_M=c, bg_M=bgC) - z) / SD for c, z in rows]
        if "all" in sets:
            return resid_all(x)
        for pH, ca, d in YCA:
            out.append((zeta(pH, p, nacl_M=1e-2, cacl2_M=ca) - zeta(pH, p, nacl_M=1e-2) - d) / SDCA)
        out.append(zeta(2.4, p, nacl_M=1e-4) / 3.0)
        return np.array(out)
    s = least_squares(r, [-7.4, 8.8, 0.3, 3.3, -3.6], bounds=([-9, 0, -4, -2, -5.7], [-3, 14, 10, 10, -3.5]))
    return unpack(np.array([*s.x[:4], 1.0, 4.0, s.x[4]]))[0]


MEM = {"E1 Creux": calib(("creux",)), "E4 all labs": calib(("all",))}


def K_hyb(p, cmg, na_mM, K0, beta, pH=7.0):
    C = cmg / MW
    g = solve(pH, p, nacl_M=na_mM / 1000, bg_M=2.5e-6, C=C, K0=K0)[2]          # charged form with self-charging
    return g / C * 100 + K0 * beta * (na_mM / 1000 + 2.5e-6) * 100


def li_hyb(p, K0, beta, I_mM, pH=5.6):
    return K_hyb(p, 6.8e-3, I_mM, K0, beta, pH)


say(f"{'interface':14s}{'model':10s}{'K0 cm':>8s}{'beta 1/M':>10s}{'chi2':>7s}{'AICc':>7s}{'Li 10/1.5':>10s}{'Li 30/1.5':>10s}"
    f"{'NaCl chi2':>10s}   cation .1/1/10/100 mM (pH 7, beta'=beta)")
say(f"{'observed':24s}{'':32s}{2.39:10.2f}{3.09:10.2f}")
for nm, p in MEM.items():
    for model in ("C", "C+pair"):
        def chi(v):
            K0, beta = 10 ** v[0], (10 ** v[1] if model == "C+pair" else 0.0)
            return sum(((np.log10(K_hyb(p, c, s, K0, beta)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA)
        best = None
        for b0 in ((-3.0,) if model == "C" else (0.0, 1.0, 2.0)):
            r = minimize(chi, [-2.2, b0], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=2000))
            if best is None or r.fun < best.fun:
                best = r
        K0 = 10 ** best.x[0]; beta = 10 ** best.x[1] if model == "C+pair" else 0.0
        k = 1 if model == "C" else 2
        a = li_hyb(p, K0, beta, 1.5); b = li_hyb(p, K0, beta, 10); c = li_hyb(p, K0, beta, 30)
        dev = ((np.log10(b / a) - np.log10(2.39)) / 0.08) ** 2 + ((np.log10(c / a) - np.log10(3.09)) / 0.08) ** 2
        ph = {I: solve(7.0, p, nacl_M=I, bg_M=2.5e-6)[1] for I in (1e-4, 1e-3, 1e-2, 1e-1)}
        cat = {I: np.exp(ph[I]) + beta * (I + 2.5e-6) for I in ph}
        say(f"{nm:14s}{model:10s}{K0*100:8.4f}{beta:10.1f}{best.fun:7.2f}{aicc(best.fun, k):7.1f}{b/a:10.2f}{c/a:10.2f}{dev:10.1f}   "
            + " / ".join(f"{cat[I]/cat[1e-3]:.2f}" for I in cat))
say("Reading: if the pair term is needed, it improves Lyu's fit and Li's NaCl ratios together; the price is a")
say("weaker (or reversed) salt response for a cationic PFAS at high salt, which the experiment would then show.")
open(os.path.join(HERE, "results_hybrid_pair.txt"), "w", encoding="utf-8").write("\n".join(OUT))
