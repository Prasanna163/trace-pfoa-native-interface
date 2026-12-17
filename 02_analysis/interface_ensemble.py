"""
Lab-ensemble native interface (picture C).

regulated_interface.py / profile_regulated.py showed that neither site heterogeneity (Sips m < 1) nor a Stern layer
improves the fit to bubble zeta from five labs: the best model is the plain charge-regulated (CR) one, and the remaining
misfit is between laboratories (Yang's curve is flatter with salt than Creux's) plus the near-salt-free points.
So the laboratory spread is treated as model uncertainty: calibrate CR separately on each lab (always with Yang's Ca
shifts and the isoelectric point pH 2.4), then propagate every member to the PFAS tests and to the predictions.
Members: E1 Creux 2007; E2 Yang 2001; E3 Takahashi 2005 + Najafi 2007; E4 all labs together.
Also: Li 2021 predictions at pH 5.6 (influent) and 7.0 (sand-buffered pore water is not reported; sensitivity only).
Run: python interface_ensemble.py -> results_interface_ensemble.txt, fig14_interface_ensemble.png
"""
import os
import sys
import numpy as np
from scipy.optimize import least_squares, minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read()
exec(src.split('say("=" * 100)')[0])          # physics, data, residual helpers (no fitting runs)
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


def resid_sets(x, sets, bgT):
    p, bgC = unpack(x)
    r = []
    if "creux" in sets:
        for pH, rows in CREUX.items():
            r += [(zeta(pH, p, nacl_M=c, bg_M=bgC) - z) / SD for c, z in rows]
    if "yang" in sets:
        for pH, rows in YANG.items():
            r += [(zeta(pH, p, nacl_M=c) - z) / SD for c, z in rows]
    if "taka" in sets:
        r += [(zeta(5.8, p, nacl_M=c, bg_M=bgT) - z) / SD for c, z in TAKA]
    if "naj" in sets:
        r += [(zeta(pH, p, nacl_M=1e-2) - z) / SD for pH, z in NAJ]
    for pH, ca, d in YCA:
        r.append((zeta(pH, p, nacl_M=1e-2, cacl2_M=ca) - zeta(pH, p, nacl_M=1e-2) - d) / SDCA)
    r.append(zeta(2.4, p, nacl_M=1e-4) / 3.0)
    return np.array(r)


MEMBERS = {"E1 Creux": ("creux",), "E2 Yang": ("yang",), "E3 Takahashi+Najafi": ("taka", "naj"),
           "E4 all labs": ("creux", "yang", "taka", "naj")}
free = [0, 1, 2, 3, 6]          # Ns, KOH, KH, KCa, Creux background; m = 1, no Stern layer
FITS = {}
say("=" * 100)
say("1. CR INTERFACE CALIBRATED SEPARATELY ON EACH LABORATORY (+ Yang Ca shifts + iep 2.4); no PFAS data")
say("=" * 100)
say(f"{'member':22s}{'sites/nm2':>10s}{'lgKOH':>7s}{'lgKH':>6s}{'lgKCa':>7s}{'n':>4s}{'rms own (mV)':>13s}{'rms other labs':>15s}"
    f"{'psi 1/10/100 mM pH7':>24s}")
for nm, sets in MEMBERS.items():
    best = None
    for x0 in ([-7.4, 8.5, 0.5, 3.3, 1.0, 4.0, -3.6], [-6.5, 7.0, 0.5, 3.3, 1.0, 4.0, -4.5], [-7.8, 10.0, 0.5, 3.3, 1.0, 4.0, -5.0]):
        x0 = np.array(x0)

        def f(xf):
            x = x0.copy(); x[free] = xf; return resid_sets(x, sets, 2e-6)
        s = least_squares(f, np.clip(x0[free], LB[free] + 1e-6, UB[free] - 1e-6), bounds=(LB[free], UB[free]))
        if best is None or s.cost < best[1]:
            x = x0.copy(); x[free] = s.x; best = (x, s.cost)
    x = best[0]; FITS[nm] = x
    p, bgC = unpack(x)
    own = resid_sets(x, sets, 2e-6)[:-10] * SD
    others = [k for k in ("creux", "yang", "taka", "naj") if k not in sets]
    oth = resid_sets(x, tuple(others), 2e-6)[:-10] * SD if others else np.array([np.nan])
    psi = [zeta(7.0, p, nacl_M=c) for c in (1e-3, 1e-2, 1e-1)]
    say(f"{nm:22s}{p['Ns']*6.022e5:10.4f}{x[1]:7.2f}{x[2]:6.2f}{x[3]:7.2f}{len(own):4d}{np.sqrt(np.mean(own**2)):13.1f}"
        f"{np.sqrt(np.mean(oth**2)):15.1f}{' / '.join(f'{v:.0f}' for v in psi):>24s}")
say("   (Creux's own background electrolyte is fitted only in members using Creux; E1/E4 put it at "
    f"{unpack(FITS['E1 Creux'])[1]*1e6:.0f} / {unpack(FITS['E4 all labs'])[1]*1e6:.0f} uM)")

# ------------------------------------------------------------------ 2. blind PFAS tests per member
say()
say("=" * 100)
say("2. BLIND PFAS TESTS PER ENSEMBLE MEMBER (K0 refitted on Lyu's six transport points only)")
say("=" * 100)
say(f"{'member':22s}{'K0 cm':>8s}{'AICc':>7s}{'pH5':>6s}{'pH6':>6s}{'pH8':>6s}" + "".join(f"{n:>13s}" for n, *_ in RAT)
    + f"{'chi2':>7s}{'chi2 NaCl':>10s}")
say(f"{'observed':22s}{'':15s}{kobs[5]/kobs[7]:6.2f}{kobs[6]/kobs[7]:6.2f}{kobs[8]/kobs[7]:6.2f}" +
    "".join(f"{li_k[a]/li_k[b]:13.2f}" for _, a, b in RAT))


def li_pred_pH(p, K0, pH):
    out = {}
    for salt, I in LI:
        na = I / 1000 if salt == "NaCl" else 0.0
        ca = I / 3000 if salt == "CaCl2" else 0.0
        C = 6.8e-3 / MW
        out[(salt, I)] = solve(pH, p, nacl_M=na, cacl2_M=ca, bg_M=2.5e-6, C=C, K0=K0)[2] / C * 100
    return out


RES = {}
for nm, x in FITS.items():
    p, _ = unpack(x)
    r = minimize_scalar(lambda lk: sum(((np.log10(Kcm(p, c, s, 10 ** lk, 0)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA),
                        bounds=(-6, -1), method="bounded")
    K0 = 10 ** r.x
    kp = {pH: Kcm(p, 1.0, 10.0, K0, 0, pH=pH) for pH, *_ in PHT}
    for pHli in (5.6, 7.0):
        pr = li_pred_pH(p, K0, pHli)
        rv = [pr[a] / pr[b] for _, a, b in RAT]
        dev = [((np.log10(v) - np.log10(li_k[a] / li_k[b])) / 0.08) ** 2 for v, (_, a, b) in zip(rv, RAT)]
        RES[(nm, pHli)] = dict(p=p, K0=K0, rv=rv, c2=sum(dev), c2na=sum(dev[:2]), aicc=aicc(r.fun, 1),
                               ph=[kp[5] / kp[7], kp[6] / kp[7], kp[8] / kp[7]])
        lab = f"{nm} (Li pH {pHli})"
        say(f"{lab:22s}"[:22] + f"{K0*100:8.4f}{aicc(r.fun,1):7.1f}{kp[5]/kp[7]:6.2f}{kp[6]/kp[7]:6.2f}{kp[8]/kp[7]:6.2f}" +
            "".join(f"{v:13.2f}" for v in rv) + f"{sum(dev):7.1f}{sum(dev[:2]):10.1f}" + f"   [{nm}, Li at pH {pHli}]")
say("   reference: A AICc 20.3, Li chi2 81 (NaCl part 34); B Le 2022 Li chi2 241")

# ------------------------------------------------------------------ 3. predictions band
say()
say("=" * 100)
say("3. REGISTERED PREDICTIONS FROM THE ENSEMBLE (bubbles, pH 7, trace PFAS, K relative to 1 mM NaCl)")
say("=" * 100)
PRED = {}
for nm, x in FITS.items():
    p, _ = unpack(x)
    ph = {I: solve(7.0, p, nacl_M=I, bg_M=2.5e-6)[1] for I in (1e-4, 1e-3, 1e-2, 1e-1)}
    an = np.array([np.exp(-(ph[I] - ph[1e-3])) for I in ph])
    cc = {I: solve(7.0, p, cacl2_M=I / 3, bg_M=2.5e-6)[1] for I in (1e-3, 1e-2)}
    ra = np.array([np.exp(-(cc[I] - ph[I])) for I in cc])
    PRED[nm] = (an, ra)
    say(f"{nm:22s} anion {' / '.join(f'{a:.2f}' for a in an)}   cation {' / '.join(f'{1/a:.2f}' for a in an)}"
        f"   Ca/Na (same I) anion {' / '.join(f'{a:.2f}' for a in ra)}  cation {' / '.join(f'{1/a:.2f}' for a in ra)}")
A = np.array([v[0] for v in PRED.values()]); C = np.array([v[1] for v in PRED.values()])
say(f"{'ENSEMBLE RANGE':22s} anion " + " / ".join(f"{lo:.2f}-{hi:.2f}" for lo, hi in zip(A.min(0), A.max(0))) +
    "   cation " + " / ".join(f"{1/hi:.2f}-{1/lo:.2f}" for lo, hi in zip(A.min(0), A.max(0))))
say(f"{'':22s} Ca/Na anion at 1, 10 mM: " + " / ".join(f"{lo:.2f}-{hi:.2f}" for lo, hi in zip(C.min(0), C.max(0))) +
    "   cation: " + " / ".join(f"{1/hi:.2f}-{1/lo:.2f}" for lo, hi in zip(C.min(0), C.max(0))))
say("B (Le 2021, both charges): 0.23 / 1 / 4.31 / 17.6, Ca/Na 4-12 for both;  A: all 1")
say("Neutral PFAS: 1 at every salt level in all three pictures (apart from salting-out, < 1.1 at 100 mM).")
open(os.path.join(HERE, "results_interface_ensemble.txt"), "w", encoding="utf-8").write("\n".join(OUT))

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
cc_ = np.logspace(-4, -0.9, 40)
for nm, col in zip(FITS, ("C0", "C1", "C2", "k")):
    p, _ = unpack(FITS[nm])
    ax[0].semilogx(cc_ * 1000, [zeta(7.0, p, nacl_M=c) for c in cc_], "-", color=col, label=nm)
for rows, m, lab in ((CREUX[7], "o", "Creux pH 7"), (YANG[7.0], "s", "Yang pH 7"), (TAKA[1:], "^", "Takahashi pH 5.8")):
    a = np.array(rows); ax[0].semilogx(a[:, 0] * 1000, a[:, 1], m, color="0.3", mfc="none", label=lab)
ax[0].plot([10, 10], [-20, -27], "D", color="0.3", mfc="none", label="Najafi pH 6.3/7.8")
ax[0].set_xlabel("NaCl (mM)"); ax[0].set_ylabel("potential / zeta (mV)"); ax[0].legend(fontsize=6); ax[0].set_title("Interface calibrated per laboratory (pH 7)")
salts = np.array([0.1, 1, 10, 100])
for nm, col in zip(FITS, ("C0", "C1", "C2", "k")):
    ax[1].loglog(salts, PRED[nm][0], "o-", color=col, label=f"{nm} anion")
    ax[1].loglog(salts, 1 / PRED[nm][0], "v--", color=col)
ax[1].loglog(salts, [0.23, 1, 4.31, 17.6], "s:", color="C3", label="B (Le), both charges")
ax[1].axhline(1, color="0.5", lw=0.8, label="A, and neutral PFAS")
ax[1].set_xlabel("NaCl (mM)"); ax[1].set_ylabel("K / K(1 mM)"); ax[1].legend(fontsize=6); ax[1].set_title("Predictions: anion (solid), cation (dashed)")
xx = np.arange(6); w = 0.16
ax[2].bar(xx - 2 * w, [li_k[a] / li_k[b] for _, a, b in RAT], w, color="0.2", label="Li 2021")
for i, (nm, col) in enumerate(zip(FITS, ("C0", "C1", "C2", "k"))):
    ax[2].bar(xx + (i - 1) * w, RES[(nm, 5.6)]["rv"], w, color=col, label=f"{nm} (chi2 {RES[(nm, 5.6)]['c2']:.0f})")
ax[2].set_xticks(xx); ax[2].set_xticklabels([r_[0] for r_ in RAT], fontsize=7, rotation=20); ax[2].set_yscale("log")
ax[2].legend(fontsize=6); ax[2].set_title("Blind test: Li 2021 (pH 5.6)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig14_interface_ensemble.png"), dpi=150)
