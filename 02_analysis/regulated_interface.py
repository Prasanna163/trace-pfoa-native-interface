"""
A better-regulated native air-water interface (picture C), fitted to bubble zeta potentials from five laboratories,
then tested blind on PFAS data.

Why: bubble data imply a diffuse charge rising as ~c^0.34 from uM to 100 mM (bubble_synthesis.py). The saturated
charge-regulated (CR) model is close to constant charge, overpredicts distilled-water potentials, and its salt response
is too weak/too strong in different places. Algebra: unsaturated OH- sites + high-potential Grahame give charge ~ c^(1/3).

Model family (phi = -e psi / kT, positive for a negative surface; charges given as magnitudes of negative charge):
  sites:   sigma_0 = F Ns [y_OH (1 - x_Ca) - y_H] / [1 + y_OH (1 + x_Ca) + y_H]
           x_OH = K_OH a_OH e^(-phi0), x_H = K_H a_H e^(phi0), y = x^m  (Sips / Langmuir-Freundlich heterogeneity m<=1)
           x_Ca = K_Ca a_Ca e^(2 phi0)  (Ca2+ complexes an OH-occupied site, Yang 2001 calibration)
  Stern:   phi0 = phi_d + sigma_d F / (R T C_S)   (C_S -> infinity recovers the plain CR model)
  diffuse: sigma_d from the general Grahame equation at phi_d;  zeta = phi_d (shear plane at the Stern plane)
  PFAS:    trace ion of charge z adsorbs with K = K0 exp(z phi_p), where phi_p = phi0 ("PFAS at the surface") or
           phi_d ("PFAS at the Stern plane"); Davies self-charging included via the PFAS charge at plane 0.
Variants: F1 plain CR (m=1, no Stern); F2 + heterogeneity m; F3 + Stern; F4 both.
Calibration data: zeta only (no PFAS):
  Creux 2007 (21 pts, pH 5/7/9, own background fitted within 2-300 uM), Yang 2001 (9 NaCl + 9 Ca shifts),
  Takahashi 2005 (4 NaCl pts, pH 5.8, background 2 uM from conductivity), Najafi 2007 (10 mM NaCl, pH 3.5-11.5),
  Kelsall 1996 isoelectric point (pH 2.4 in 0.1 mM).
Blind tests: Lyu & Brusseau 2020 transport (K0 only refitted) and pH series; Li et al. 2021 (NaCl, CaCl2);
  salt exponent vs Li/Lyu; Kelsall DoTAB reversal; distilled-water potentials (Takahashi, Creux, Graciaa).
Run: python regulated_interface.py -> results_regulated_interface.txt, fig14_regulated_interface.png
"""
import os
import sys
import numpy as np
from scipy.optimize import brentq, least_squares, minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
KT, GM, MW = 25.69, 4e-6, 414.07
OUT = []


def say(s=""):
    print(s); OUT.append(s)


# ------------------------------------------------------------------ physics
def native(phi0, pH, p, ca_M=0.0):
    phi0 = np.clip(phi0, -150, 150)
    xoh = p["Koh"] * 10 ** -(14 - pH) * np.exp(-phi0)
    xh = p["Kh"] * 10 ** -pH * np.exp(phi0)
    yoh, yh = xoh ** p["m"], xh ** p["m"]
    xca = p["Kca"] * ca_M * np.exp(2 * phi0) if ca_M > 0 else 0.0
    return F * p["Ns"] * (yoh * (1 - xca) - yh) / (1 + yoh * (1 + xca) + yh)


def solve(pH, p, nacl_M=0.0, cacl2_M=0.0, bg_M=0.0, C=0.0, K0=0.0, plane=0):
    """returns phi_d (zeta), phi0, Gamma_PFAS (mol/m2) for a trace anionic PFAS (z=-1) at C mol/m3"""
    acid = 10 ** -pH + 10 ** -(14 - pH) + bg_M
    ions = [(+1, 1000 * (nacl_M + acid) + C), (-1, 1000 * (nacl_M + 2 * cacl2_M + acid) + C)]
    if cacl2_M > 0:
        ions.append((+2, 1000 * cacl2_M))
    CS = p["CS"]

    def sig_d(phid):
        s2 = 2 * EPS * R * T * sum(c * np.expm1(z * phid) for z, c in ions)
        return np.sqrt(max(s2, 0.0)) * np.sign(phid)

    def parts(phid):
        sd = sig_d(phid)
        phi0 = phid + (sd * F / (R * T * CS) if np.isfinite(CS) else 0.0)
        php = phi0 if plane == 0 else phid
        x = K0 * C * np.exp(-np.clip(php, -150, 150))
        g = x / (1 + x / GM)
        return sd, phi0, g

    def resid(phid):
        sd, phi0, g = parts(phid)
        return sd - (F * g + native(phi0, pH, p, cacl2_M))
    phid = brentq(resid, -20, 25, xtol=1e-12, rtol=1e-12)
    sd, phi0, g = parts(phid)
    return phid, phi0, g


def zeta(pH, p, **kw):
    return -KT * solve(pH, p, **kw)[0]


# ------------------------------------------------------------------ calibration data (zeta, mV)
CREUX = {5: [(1e-7, -38), (1e-5, -31), (1e-4, -26), (1e-3, -17), (1e-2, -12)],
         7: [(1e-7, -64), (1e-6, -63), (4.5e-6, -61), (1e-5, -59), (6.6e-5, -52), (1e-4, -48), (3e-4, -44),
             (1e-3, -38), (5e-3, -25), (2.8e-2, -14)],
         9: [(1e-7, -70), (1e-6, -68), (1e-5, -60), (1e-4, -52), (1e-3, -32), (1e-2, -20)]}
YANG = {5.6: [(1e-3, -25), (1e-2, -20), (1e-1, -12)], 7.0: [(1e-3, -34), (1e-2, -27), (1e-1, -18)],
        9.0: [(1e-3, -46), (1e-2, -37), (1e-1, -28)]}
TAKA = [(2e-6 * 0, -37), (1e-4, -35), (1e-3, -23), (1e-2, -20)]   # pH 5.8; first point distilled water
NAJ = [(3.5, -7), (6.3, -20), (7.8, -27), (8.5, -24), (11.5, -28)]  # 10 mM NaCl
line = {0: (5.0, 2.5, -6.33), 1e-5: (-4.0, 4.0, -5.5), 1e-4: (10.0, 2.6, -5.67), 1e-3: (8.0, 2.8, -3.93)}
zy = lambda ca, pH: line[ca][0] + line[ca][2] * (pH - line[ca][1])
YCA = [(pH, ca, zy(ca, pH) - zy(0, pH)) for pH in (5.6, 7.0, 9.0) for ca in (1e-5, 1e-4, 1e-3)]
SD, SDCA = 4.0, 3.0
NAMES = ["lNs", "lKoh", "lKh", "lKca", "m", "lCS", "lbgC"]


def unpack(x):
    d = dict(zip(NAMES, x))
    return {"Ns": 10 ** d["lNs"], "Koh": 10 ** d["lKoh"], "Kh": 10 ** d["lKh"], "Kca": 10 ** d["lKca"], "m": d["m"],
            "CS": 10 ** d["lCS"] if d["lCS"] < 3.9 else np.inf}, 10 ** d["lbgC"]


def resid_all(x, split=False):
    p, bgC = unpack(x)
    r = {"Creux": [], "Yang": [], "Takahashi": [], "Najafi": [], "Ca shifts": [], "iep": []}
    for pH, rows in CREUX.items():
        r["Creux"] += [(zeta(pH, p, nacl_M=c, bg_M=bgC) - z) / SD for c, z in rows]
    for pH, rows in YANG.items():
        r["Yang"] += [(zeta(pH, p, nacl_M=c) - z) / SD for c, z in rows]
    r["Takahashi"] += [(zeta(5.8, p, nacl_M=c, bg_M=2e-6) - z) / SD for c, z in TAKA]
    r["Najafi"] += [(zeta(pH, p, nacl_M=1e-2) - z) / SD for pH, z in NAJ]
    for pH, ca, d in YCA:
        r["Ca shifts"].append((zeta(pH, p, nacl_M=1e-2, cacl2_M=ca) - zeta(pH, p, nacl_M=1e-2) - d) / SDCA)
    r["iep"].append(zeta(2.4, p, nacl_M=1e-4) / 3.0)
    return r if split else np.concatenate([np.array(v) for v in r.values()])


LB = np.array([-9, 0, -4, -2, 0.1, -2, -5.7]); UB = np.array([-3, 14, 10, 10, 1.0, 4.0, -3.5])
VARIANTS = {"F1 plain CR": {"m": 1.0, "lCS": 4.0}, "F2 + heterogeneity": {"lCS": 4.0},
            "F3 + Stern layer": {"m": 1.0}, "F4 heterogeneity + Stern": {}}


def fit(fixed):
    free = [i for i, n in enumerate(NAMES) if n not in fixed]
    best = None
    for lNs in (-7.5, -6.0):
        for lK in (5.0, 9.0):
            for m0 in (1.0, 0.4):
                for lcs in (0.0, 1.0):
                    x0 = np.array([lNs, lK, 0.0, 3.0, m0, lcs, -4.5])
                    for n, v in fixed.items():
                        x0[NAMES.index(n)] = v
                    if "m" in fixed and m0 != 1.0:
                        continue
                    if "lCS" in fixed and lcs != 0.0:
                        continue

                    def f(xf):
                        x = x0.copy(); x[free] = xf; return resid_all(x)
                    try:
                        s = least_squares(f, np.clip(x0[free], LB[free] + 1e-6, UB[free] - 1e-6), bounds=(LB[free], UB[free]))
                    except Exception as e:
                        continue
                    x = x0.copy(); x[free] = s.x
                    if best is None or s.cost < best[1]:
                        best = (x, s.cost, len(free))
    return best


# PFAS test data (moved above the calibration so other scripts can import the definitions)
DATA = [(1.0, 10.0, 0.0021, 0.05), (0.1, 10.0, 0.0027, 0.05), (0.01, 10.0, 0.0040, 0.05),
        (1.0, 1.0, 0.0021 * 0.08 / 0.56, 0.30), (1.0, 5.0, 0.0021 * 0.23 / 0.56, 0.10), (1.0, 100.0, 0.0021 * 0.84 / 0.56, 0.05)]
PHT = [(5, 0.63, 0.74), (6, 0.47, 0.78), (7, 0.48, 0.76), (8, 0.42, 0.77)]
kobs = {pH: aw * sw / (1 - sw) for pH, aw, sw in PHT}
SWL = 0.64
LI = {("NaCl", 1.5): (2.12, 1.03), ("NaCl", 10): (3.66, 1.06), ("NaCl", 30): (4.36, 1.03),
      ("CaCl2", 1.5): (3.55, 1.08), ("CaCl2", 10): (4.09, 1.12), ("CaCl2", 30): (4.73, 1.14)}
AI_TH = (1.64 - 1 - 0.03 / SWL) / 0.00193
li_k = {k: (ru - 1 - (rs - 1) / SWL) / AI_TH for k, (ru, rs) in LI.items()}
RAT = [("NaCl 10/1.5", ("NaCl", 10), ("NaCl", 1.5)), ("NaCl 30/1.5", ("NaCl", 30), ("NaCl", 1.5)),
       ("CaCl2 30/1.5", ("CaCl2", 30), ("CaCl2", 1.5)), ("Ca/Na 1.5", ("CaCl2", 1.5), ("NaCl", 1.5)),
       ("Ca/Na 10", ("CaCl2", 10), ("NaCl", 10)), ("Ca/Na 30", ("CaCl2", 30), ("NaCl", 30))]
aicc = lambda c2, k, n=6: c2 + 2 * k + 2 * k * (k + 1) / (n - k - 1)


def Kcm(p, cmg, na_mM, K0, plane, pH=7.0, ca_M=0.0):
    C = cmg / MW
    return solve(pH, p, nacl_M=na_mM / 1000, cacl2_M=ca_M, bg_M=2.5e-6, C=C, K0=K0, plane=plane)[2] / C * 100



say("=" * 100)
say("1. CALIBRATION ON BUBBLE ZETA FROM FIVE LABORATORIES (no PFAS data)")
say("=" * 100)
FITS = {}
for nm, fx in VARIANTS.items():
    x, cost, k = fit(fx)
    FITS[nm] = x
n_obs = len(resid_all(FITS["F1 plain CR"]))
say(f"{'variant':26s}{'Ns/nm2':>8s}{'lgKOH':>7s}{'lgKH':>6s}{'lgKCa':>7s}{'m':>6s}{'C_S F/m2':>9s}{'bgCreux uM':>11s}{'chi2':>8s}{'k':>3s}{'AIC':>8s}")
for nm, x in FITS.items():
    p, bg = unpack(x)
    c2 = float(np.sum(resid_all(x) ** 2)); k = 7 - len(VARIANTS[nm])
    cs = "inf" if not np.isfinite(p["CS"]) else f"{p['CS']:.2f}"
    say(f"{nm:26s}{p['Ns']*6.022e5:8.4f}{x[1]:7.2f}{x[2]:6.2f}{x[3]:7.2f}{p['m']:6.2f}{cs:>9s}{bg*1e6:11.0f}{c2:8.1f}{k:3d}{c2+2*k:8.1f}")
say(f"   ({n_obs} observations: zeta at 4 mV, Ca shifts at 3 mV, iep at 3 mV)")
say("rms by dataset (mV):")
for nm, x in FITS.items():
    r = resid_all(x, split=True)
    say(f"   {nm:26s}" + "  ".join(f"{k} {np.sqrt(np.mean(np.array(v)**2))*(SDCA if k=='Ca shifts' else 3.0 if k=='iep' else SD):5.1f}" for k, v in r.items()))

say()
say("Diffuse charge implied by each model at pH 7 (C/m2) and the slope d ln sigma / d ln c (data: ~0.34):")
for nm, x in FITS.items():
    p, _ = unpack(x)
    cs = [1e-5, 1e-4, 1e-3, 1e-2, 1e-1]
    sig = []
    for c in cs:
        phid, phi0, _ = solve(7.0, p, nacl_M=c)
        sig.append(native(phi0, 7.0, p))
    sl = np.polyfit(np.log(cs), np.log(np.abs(sig)), 1)[0]
    say(f"   {nm:26s}" + " ".join(f"{s:.1e}" for s in sig) + f"   slope {sl:.2f}")
say("Distilled water (zeta, mV): observed Takahashi -37 (pH 5.8), Creux -64 and Graciaa -65 (~pH 7)")
for nm, x in FITS.items():
    p, _ = unpack(x)
    say(f"   {nm:26s} pH 5.8 / 2 uM: {zeta(5.8, p, bg_M=2e-6):6.0f}   pH 7 / 2 uM: {zeta(7.0, p, bg_M=2e-6):6.0f}"
        f"   pH 7 / 60 uM: {zeta(7.0, p, bg_M=6e-5):6.0f}")

# ------------------------------------------------------------------ 2. blind PFAS tests
say()
say("=" * 100)
say("2. BLIND TESTS ON PFAS DATA (K0 refitted on Lyu's six transport points; nothing else)")
say("=" * 100)
def li_pred(p, K0, plane):
    out = {}
    for salt, I in LI:
        na = I / 1000 if salt == "NaCl" else 0.0
        ca = I / 3000 if salt == "CaCl2" else 0.0
        C = 6.8e-3 / MW
        out[(salt, I)] = solve(5.6, p, nacl_M=na, cacl2_M=ca, bg_M=2.5e-6, C=C, K0=K0, plane=plane)[2] / C * 100
    return out


say(f"{'variant / PFAS plane':36s}{'K0 cm':>8s}{'AICc':>7s}{'pH5':>6s}{'pH6':>6s}{'pH8':>6s}" + "".join(f"{n:>13s}" for n, *_ in RAT) + f"{'Li chi2':>9s}")
say(f"{'observed':36s}{'':15s}{kobs[5]/kobs[7]:6.2f}{kobs[6]/kobs[7]:6.2f}{kobs[8]/kobs[7]:6.2f}" +
    "".join(f"{li_k[a]/li_k[b]:13.2f}" for _, a, b in RAT))
RES = {}
for nm, x in FITS.items():
    p, _ = unpack(x)
    planes = (0, 1) if np.isfinite(p["CS"]) else (0,)
    for plane in planes:
        lab = f"{nm} / {'surface' if plane == 0 else 'Stern plane'}"
        r = minimize_scalar(lambda lk: sum(((np.log10(Kcm(p, c, s, 10 ** lk, plane)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA),
                            bounds=(-6, -1), method="bounded")
        K0 = 10 ** r.x
        kp = {pH: Kcm(p, 1.0, 10.0, K0, plane, pH=pH) for pH, *_ in PHT}
        pr = li_pred(p, K0, plane)
        rv = [pr[a] / pr[b] for _, a, b in RAT]
        c2 = sum(((np.log10(v) - np.log10(li_k[a] / li_k[b])) / 0.08) ** 2 for v, (_, a, b) in zip(rv, RAT))
        c2na = sum(((np.log10(v) - np.log10(li_k[a] / li_k[b])) / 0.08) ** 2 for v, (_, a, b) in list(zip(rv, RAT))[:2])
        RES[lab] = dict(p=p, plane=plane, K0=K0, aicc=aicc(r.fun, 1), c2=c2, c2na=c2na, rv=rv,
                        ph=[kp[5] / kp[7], kp[6] / kp[7], kp[8] / kp[7]], absli=pr)
        say(f"{lab:36s}{K0*100:8.4f}{aicc(r.fun,1):7.1f}{kp[5]/kp[7]:6.2f}{kp[6]/kp[7]:6.2f}{kp[8]/kp[7]:6.2f}" +
            "".join(f"{v:13.2f}" for v in rv) + f"{c2:9.1f}")
say("   reference: A self-charging AICc 20.3 / Li chi2 81; B Le 2022 Li chi2 241; previous joint CR AICc 14.1 / Li chi2 30")
say("Absolute K_i for Li (cm), observed vs model: " + "; ".join(
    f"{lab.split(' /')[0][:2]}{'s' if v['plane']==0 else 'd'} NaCl1.5 {v['absli'][('NaCl',1.5)]:.4f}" for lab, v in RES.items())
    + f"  (observed {li_k[('NaCl',1.5)]:.4f})")

# ------------------------------------------------------------------ 3. salt exponent, DoTAB, zeta-slope
say()
say("=" * 100)
say("3. SALT EXPONENT d lnK/d lnI (pH 5.6, Li conditions), DoTAB REVERSAL, AND THE ZETA SLOPE")
say("=" * 100)
say("Li 2021 observed: 0.46 (1.5->10 mM), 0.23 (10->30 mM).  Lyu observed: 0.66 (1->5), 1.28 (5->10), 0.18 (10->100)")


def phi_trace(p, plane, I_M, pH, ca_M=0.0):
    phid, phi0, _ = solve(pH, p, nacl_M=I_M if ca_M == 0 else 0.0, cacl2_M=ca_M, bg_M=2.5e-6)
    return (phi0 if plane == 0 else phid), phid


for lab, v in RES.items():
    p, pl = v["p"], v["plane"]
    f = lambda I, pH: -phi_trace(p, pl, I, pH)[0]
    e1 = (f(1e-2, 5.6) - f(1.5e-3, 5.6)) / np.log(10 / 1.5); e2 = (f(3e-2, 5.6) - f(1e-2, 5.6)) / np.log(3)
    l1 = (f(5e-3, 7) - f(1e-3, 7)) / np.log(5); l2 = (f(1e-2, 7) - f(5e-3, 7)) / np.log(2); l3 = (f(1e-1, 7) - f(1e-2, 7)) / np.log(10)
    # zeta slope: d ln K_anion / d (e zeta / kT) over 0.1 -> 100 mM at pH 7 (C: 1 if PFAS sees zeta)
    a0, d0 = phi_trace(p, pl, 1e-4, 7.0); a1, d1 = phi_trace(p, pl, 1e-1, 7.0)
    zs = (a1 - a0) / (d1 - d0)
    sig0 = native(0.0, 6.9, p); K0d = sig0 / F / (1.5e-4) * 100
    v.update(zslope=zs, K0dot=K0d)
    say(f"   {lab:36s} Li-cond {e1:.2f}, {e2:.2f} | Lyu-cond {l1:.2f}, {l2:.2f}, {l3:.2f} | zeta slope {zs:.2f} | "
        f"DoTAB K0 needed {K0d:.4f} cm ({K0d/(v['K0']*100):.1f} x PFOA)")

# ------------------------------------------------------------------ 4. predictions for the decisive experiment
say()
say("=" * 100)
say("4. PREDICTIONS FOR THE DECISIVE EXPERIMENT (bubbles, pH 7, trace PFAS, K relative to 1 mM NaCl)")
say("=" * 100)
say(f"{'variant / plane':36s}{'anion .1/1/10/100 mM':>28s}{'cation .1/1/10/100 mM':>28s}{'Ca/Na anion 1, 10 mM':>22s}{'Ca/Na cation':>16s}")
PRED = {}
for lab, v in RES.items():
    p, pl = v["p"], v["plane"]
    ph = {I: phi_trace(p, pl, I, 7.0)[0] for I in (1e-4, 1e-3, 1e-2, 1e-1)}
    an = [np.exp(-(ph[I] - ph[1e-3])) for I in ph]; ca = [np.exp(ph[I] - ph[1e-3]) for I in ph]
    cc = {I: phi_trace(p, pl, I, 7.0, ca_M=I / 3)[0] for I in (1e-3, 1e-2)}
    ra = [np.exp(-(cc[I] - ph[I])) for I in cc]; rc = [np.exp(cc[I] - ph[I]) for I in cc]
    PRED[lab] = (an, ca, ra, rc)
    say(f"{lab:36s}{' / '.join(f'{a:.2f}' for a in an):>28s}{' / '.join(f'{a:.2f}' for a in ca):>28s}"
        f"{' / '.join(f'{a:.2f}' for a in ra):>22s}{' / '.join(f'{a:.2f}' for a in rc):>16s}")
say("B (Le 2021, both charges): 0.23 / 1 / 4.31 / 17.6;  A: 1 / 1 / 1 / 1")

open(os.path.join(HERE, "results_regulated_interface.txt"), "w", encoding="utf-8").write("\n".join(OUT))

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
cols = {5: "C2", 5.6: "C2", 7: "C0", 7.0: "C0", 9: "C3", 9.0: "C3"}
best = min(FITS, key=lambda n: np.sum(resid_all(FITS[n]) ** 2) + 2 * (7 - len(VARIANTS[n])))
p, bgC = unpack(FITS[best])
cc = np.logspace(-7, -0.9, 60)
for pH, rows in CREUX.items():
    a = np.array(rows); ax[0].semilogx(a[:, 0] * 1000, a[:, 1], "o", color=cols[pH], mfc="none")
    ax[0].semilogx(cc * 1000, [zeta(pH, p, nacl_M=c, bg_M=bgC) for c in cc], "-", color=cols[pH], label=f"Creux pH {pH}")
for pH, rows in YANG.items():
    a = np.array(rows); ax[0].semilogx(a[:, 0] * 1000, a[:, 1], "s", color=cols[pH])
    ax[0].semilogx(cc[cc > 1e-4] * 1000, [zeta(pH, p, nacl_M=c) for c in cc[cc > 1e-4]], "--", color=cols[pH], label=f"Yang pH {pH}")
a = np.array(TAKA); a[0, 0] = 2e-6
ax[0].semilogx(a[:, 0] * 1000, a[:, 1], "^", color="C1", label="Takahashi pH 5.8")
ax[0].semilogx(cc * 1000, [zeta(5.8, p, nacl_M=c, bg_M=2e-6) for c in cc], ":", color="C1")
ax[0].set_xlabel("NaCl (mM)"); ax[0].set_ylabel("zeta (mV)"); ax[0].legend(fontsize=6, ncol=2); ax[0].set_title(f"Best bubble fit: {best}")
II = np.logspace(-4, -0.5, 40)
for lab, v in RES.items():
    f = np.array([-phi_trace(v["p"], v["plane"], I, 7.0)[0] for I in II])
    ax[1].semilogx(II * 1000, np.gradient(f, np.log(II)), label=lab, lw=1.2)
ax[1].axhline(0.654, color="C1", ls="--", lw=0.8, label="B (Le) 0.654")
ax[1].plot([3.9, 17.3], [0.46, 0.23], "ks", label="Li 2021")
ax[1].plot([2.2, 7.1, 31.6], [0.66, 1.28, 0.18], "k^", label="Lyu 2020")
ax[1].set_xlabel("ionic strength (mM)"); ax[1].set_ylabel("d ln K / d ln I (anion)"); ax[1].legend(fontsize=5.5); ax[1].set_ylim(-0.05, 1.4)
ax[1].set_title("Salt exponent")
labs = list(RES); xx = np.arange(6); w = 0.8 / (len(labs) + 1)
ax[2].bar(xx - 0.4 + w / 2, [li_k[a] / li_k[b] for _, a, b in RAT], w, color="k", label="Li 2021")
for i, lab in enumerate(labs):
    ax[2].bar(xx - 0.4 + w * (i + 1.5), RES[lab]["rv"], w, label=f"{lab} (chi2 {RES[lab]['c2']:.0f})")
ax[2].set_xticks(xx); ax[2].set_xticklabels([r_[0] for r_ in RAT], fontsize=7, rotation=20); ax[2].set_yscale("log")
ax[2].legend(fontsize=5.5); ax[2].set_title("Blind test: Li 2021")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig14_regulated_interface.png"), dpi=150)
