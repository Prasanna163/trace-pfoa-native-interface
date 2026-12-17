"""
Does PFAS feel a larger potential than zeta? Stern-layer variants of the all-lab CR interface.

profile_regulated.py: the bubble fit is insensitive to a Stern capacitance C_S >= 0.3 F/m2 (chi2 +3 on 318) and
only clearly worse at 0.1 F/m2 (+20). With a Stern layer, sites and PFAS heads at the surface see phi0, while zeta
reports phi_d < phi0. Here: refit the interface at fixed C_S (inf, 1, 0.5, 0.3, 0.2, 0.1 F/m2), then with no PFAS data
in the calibration, test on Lyu (AICc, pH) and Li 2021 at the reported pH 5.6, and report the 'zeta slope'
d ln K_anion / d(e zeta/kT) that the proposed experiment will measure directly.
Also recorded: Li 2021 bubble column (no sand): spread of C/C0 along the column at 10 min was 0.87-1.25 (1.5 mM NaCl)
and 0.73-1.70 (30 mM NaCl) [data, text]; early-time spread ~ K_i, so the bubble-column NaCl 30/1.5 ratio is ~2.6
(semi-quantitative).
Run: python stern_check.py -> results_stern_check.txt
"""
import os
import numpy as np
from scipy.optimize import least_squares, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


def li_pred(p, K0, plane, pH=5.6):
    out = {}
    for salt, I in LI:
        na = I / 1000 if salt == "NaCl" else 0.0
        ca = I / 3000 if salt == "CaCl2" else 0.0
        C = 6.8e-3 / MW
        out[(salt, I)] = solve(pH, p, nacl_M=na, cacl2_M=ca, bg_M=2.5e-6, C=C, K0=K0, plane=plane)[2] / C * 100
    return out


bub = (1.70 - 0.73) / (1.25 - 0.87)
say(f"Li 2021 bubble column, NaCl 30/1.5 mM, early-time C/C0 spread ratio: {bub:.2f} (sand columns: 3.09)")
say()
free = [0, 1, 2, 3, 6]
say(f"{'C_S F/m2':>9s}{'bubble chi2':>12s}{'Lyu AICc':>9s}{'pH5':>6s}{'pH8':>6s}{'Li 10/1.5':>10s}{'Li 30/1.5':>10s}"
    f"{'Ca/Na1.5':>9s}{'Ca/Na10':>8s}{'Li chi2':>8s}{'NaCl chi2':>10s}{'zeta slope':>11s}   anion .1/1/10/100 mM (pH 7)")
say(f"{'observed':>9s}{'':21s}{1.18:6.2f}{0.93:6.2f}{2.39:10.2f}{3.09:10.2f}{2.26:9.2f}{1.13:8.2f}")
ROWS = []
for lcs in (4.0, 0.0, np.log10(0.5), np.log10(0.3), np.log10(0.2), -1.0):
    best = None
    for x0 in ([-7.4, 8.5, 0.5, 3.3, 1.0, lcs, -3.6], [-6.5, 7.0, 0.5, 3.3, 1.0, lcs, -4.5]):
        x0 = np.array(x0)

        def f(xf):
            x = x0.copy(); x[free] = xf; return resid_all(x)
        s = least_squares(f, np.clip(x0[free], LB[free] + 1e-6, UB[free] - 1e-6), bounds=(LB[free], UB[free]))
        if best is None or s.cost < best[1]:
            x = x0.copy(); x[free] = s.x; best = (x, s.cost)
    x = best[0]; p, _ = unpack(x); c2b = 2 * best[1]
    r = minimize_scalar(lambda lk: sum(((np.log10(Kcm(p, c, s_, 10 ** lk, 0)) - np.log10(k)) / sd) ** 2 for c, s_, k, sd in DATA),
                        bounds=(-6, -1), method="bounded")
    K0 = 10 ** r.x
    kp = {pH: Kcm(p, 1.0, 10.0, K0, 0, pH=pH) for pH in (5, 7, 8)}
    pr = li_pred(p, K0, 0)
    rv = [pr[a] / pr[b] for _, a, b in RAT]
    dev = [((np.log10(v) - np.log10(li_k[a] / li_k[b])) / 0.08) ** 2 for v, (_, a, b) in zip(rv, RAT)]
    s0 = solve(7.0, p, nacl_M=1e-4, bg_M=2.5e-6); s1 = solve(7.0, p, nacl_M=1e-1, bg_M=2.5e-6)
    zs = (s1[1] - s0[1]) / (s1[0] - s0[0])
    ph = {I: solve(7.0, p, nacl_M=I, bg_M=2.5e-6)[1] for I in (1e-4, 1e-3, 1e-2, 1e-1)}
    an = [np.exp(-(ph[I] - ph[1e-3])) for I in ph]
    cs = "inf" if lcs >= 3.9 else f"{10**lcs:.2f}"
    say(f"{cs:>9s}{c2b:12.1f}{aicc(r.fun,1):9.1f}{kp[5]/kp[7]:6.2f}{kp[8]/kp[7]:6.2f}{rv[0]:10.2f}{rv[1]:10.2f}{rv[3]:9.2f}{rv[4]:8.2f}"
        f"{sum(dev):8.1f}{sum(dev[:2]):10.1f}{zs:11.2f}   " + " / ".join(f"{a:.2f}" for a in an))
say("   zeta slope = change in ln K_anion per unit change in e*zeta/kT from 0.1 to 100 mM NaCl (1 = PFAS sees zeta)")
say("   reference: A AICc 20.3, Li chi2 81 (NaCl 34); B Le 2022 Li chi2 241; bubble chi2 of the plain model 317.7")
open(os.path.join(HERE, "results_stern_check.txt"), "w", encoding="utf-8").write("\n".join(OUT))
