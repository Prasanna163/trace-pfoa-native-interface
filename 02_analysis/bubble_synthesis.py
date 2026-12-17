"""
Multi-laboratory synthesis of bare air-water interface (bubble) zeta potentials, and what it implies for picture C.

Data (all read from figures, about +-3 mV, labelled by source):
  Creux 2007 (NaCl, pH 5/7/9)             -- as digitised earlier (recalibrate_joint.py)
  Yang 2001 Fig. 5 (NaCl, pH 5.6/7/9)     -- as digitised earlier
  Takahashi 2005 Fig. 7 (NaCl, pH ~5.8, distilled water + NaCl), Fig. 11 (pH series, iep ~4.5), Fig. 8 (MgCl2)
  Najafi 2007 Fig. 5 (10 mM NaCl, pH series, iep 2.2-2.4); the same figure replots Li & Somasundaran 1991
  Kelsall 1996 (NaClO4; iep ~2.4 independent of 1e-5..1e-3 M; DoTAB reverses the charge at 1.5e-7 M, pH 6.9)
  Graciaa 1995 (deionised water, -65 mV, single value)
Sections:
  1. Cross-lab table at pH 5.5-7.5 and the Grahame charge implied by each point (a lower bound on the diffuse charge)
  2. Model-free picture C: anion trace-adsorption ratios predicted directly from each lab's zeta curve (zeta used as
     the potential), compared with Li 2021 and Lyu & Brusseau 2020
  3. Charge-regulated (CR) interface refitted on all labs (NaCl >= 0.1 mM) + Ca shifts + the isoelectric point, with
     and without a shear plane; then blind tests (Lyu transport AICc, Lyu pH, Li 2021)
  4. Low-ionic-strength check (distilled water)
  5. Kelsall's DoTAB charge reversal as a trace cationic-surfactant test of the native charge
Run: python bubble_synthesis.py -> results_bubble_synthesis.txt, fig12_bubble_synthesis.png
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


def gc(c_M):
    """Grahame prefactor sqrt(8 eps R T c), c in mol/L -> C/m2."""
    return np.sqrt(8 * EPS * R * T * 1000 * c_M)


def kappa(I_M):
    return 1 / (0.304e-9 / np.sqrt(I_M))


# ------------------------------------------------------------------ data
CREUX = {5: [(1e-7, -38), (1e-5, -31), (1e-4, -26), (1e-3, -17), (1e-2, -12)],
         7: [(1e-7, -64), (1e-6, -63), (4.5e-6, -61), (1e-5, -59), (6.6e-5, -52), (1e-4, -48), (3e-4, -44),
             (1e-3, -38), (5e-3, -25), (2.8e-2, -14)],
         9: [(1e-7, -70), (1e-6, -68), (1e-5, -60), (1e-4, -52), (1e-3, -32), (1e-2, -20)]}
YANG = {5.6: [(1e-3, -25), (1e-2, -20), (1e-1, -12)], 7.0: [(1e-3, -34), (1e-2, -27), (1e-1, -18)],
        9.0: [(1e-3, -46), (1e-2, -37), (1e-1, -28)]}
TAKA = {5.8: [(2e-6, -37), (1e-4, -35), (1e-3, -23), (1e-2, -20)]}           # Fig. 7, first point distilled water
TAKA_MG = [(1e-4, -27), (1e-3, -14), (1e-2, -4)]                              # Fig. 8, MgCl2 in distilled water
NAJ = [(6.3, 1e-2, -20), (7.8, 1e-2, -27), (8.5, 1e-2, -24)]                  # Fig. 5, 10 mM NaCl
LISOM = [(6.3, 1e-2, -40), (8.0, 1e-2, -52)]                                  # Li & Somasundaran via Najafi Fig. 5
IEP = {"Kelsall 1996 (NaClO4 1e-5..1e-3 M)": 2.4, "Najafi 2007 (10 mM NaCl)": 2.3, "Takahashi 2005 (HCl, no salt)": 4.5}

line = {0: (5.0, 2.5, -6.33), 1e-5: (-4.0, 4.0, -5.5), 1e-4: (10.0, 2.6, -5.67), 1e-3: (8.0, 2.8, -3.93)}
zy = lambda ca, pH: line[ca][0] + line[ca][2] * (pH - line[ca][1])
YCA = [(pH, ca, zy(ca, pH) - zy(0, pH)) for pH in (5.6, 7.0, 9.0) for ca in (1e-5, 1e-4, 1e-3)]

# ------------------------------------------------------------------ 1. cross-lab table
say("=" * 96)
say("1. BARE BUBBLE ZETA POTENTIAL ACROSS LABORATORIES (NaCl, pH 5.5-7.8) AND THE GRAHAME CHARGE IT IMPLIES")
say("=" * 96)
rows = []
for c, z in CREUX[7]: rows.append(("Creux 2007", 7.0, c, z))
for c, z in YANG[5.6]: rows.append(("Yang 2001", 5.6, c, z))
for c, z in YANG[7.0]: rows.append(("Yang 2001", 7.0, c, z))
for c, z in TAKA[5.8]: rows.append(("Takahashi 2005", 5.8, c, z))
for pH, c, z in NAJ[:2]: rows.append(("Najafi 2007", pH, c, z))
for pH, c, z in LISOM: rows.append(("Li & Somasundaran 1991*", pH, c, z))
rows.append(("Graciaa 1995", np.nan, 2e-6, -65))
say(f"{'source':26s}{'pH':>5s}{'NaCl (M)':>10s}{'zeta (mV)':>10s}{'charge >= (C/m2)':>18s}")
sig_pts = []
for src, pH, c, z in rows:
    I = c + (2e-6 if c < 1e-4 else 0)
    s = gc(I) * np.sinh(abs(z) / (2 * KT))
    sig_pts.append((src, I, s))
    say(f"{src:26s}{pH:5.1f}{c:10.0e}{z:10.0f}{s:18.2e}")
say("   * replotted by Najafi 2007; 15-25 mV more negative than every other laboratory, so excluded from fits")
say("   Distilled-water points use I = 2 uM (Takahashi reports conductivity < 1.5 uS/cm).")
good = [(I, s) for src, I, s in sig_pts if not src.startswith("Li &")]
Ig, sg = np.log10([g[0] for g in good]), np.log10([g[1] for g in good])
slope, icpt = np.polyfit(Ig, sg, 1)
say(f"Fit over all laboratories: implied charge ~ c^{slope:.2f} (from {10**(icpt+slope*-5.7):.1e} C/m2 at 2 uM "
    f"to {10**(icpt-1):.1e} C/m2 at 100 mM)")
say("   A fixed charge would give slope 0. The interface charge grows with salt over five decades: it is regulated.")
say("At 10 mM NaCl, pH 5.8-7.8, five laboratories: Creux ~-20, Yang -20/-27, Takahashi -20, Najafi -20/-27, "
    "Li & Somasundaran -40 mV.")
say("Isoelectric points: " + "; ".join(f"{k} pH {v}" for k, v in IEP.items()))

# ------------------------------------------------------------------ 2. model-free picture C
say()
say("=" * 96)
say("2. MODEL-FREE PICTURE C: TRACE ANION ADSORPTION RATIO = exp(delta zeta / 25.7 mV), FROM EACH LAB'S OWN CURVE")
say("=" * 96)


def interp_zeta(curve, c):
    cs, zs = np.log10([r[0] for r in curve]), np.array([r[1] for r in curve])
    if np.log10(c) > cs.max() + 1e-9 or np.log10(c) < cs.min() - 1e-9:
        return np.nan
    return np.interp(np.log10(c), cs, zs)


def creux_at(pH, c):
    z5, z7 = interp_zeta(CREUX[5], c), interp_zeta(CREUX[7], c)
    return z5 + (z7 - z5) * (pH - 5) / 2


curves = {"Creux (pH 5.6, interpolated)": lambda c: creux_at(5.6, c),
          "Creux (pH 7)": lambda c: interp_zeta(CREUX[7], c),
          "Yang (pH 5.6)": lambda c: interp_zeta(YANG[5.6], c),
          "Yang (pH 7)": lambda c: interp_zeta(YANG[7.0], c),
          "Takahashi (pH 5.8)": lambda c: interp_zeta(TAKA[5.8], c)}
li_obs = {"Li NaCl 10/1.5": 2.39, "Li NaCl 30/1.5": 3.09}
lyu_obs = {"Lyu 1/10": 0.08 / 0.56 / 1, "Lyu 5/10": 0.23 / 0.56, "Lyu 100/10": 0.84 / 0.56}
pairs = {"Li NaCl 10/1.5": (1e-2, 1.5e-3), "Li NaCl 30/1.5": (3e-2, 1.5e-3),
         "Lyu 1/10": (1e-3, 1e-2), "Lyu 5/10": (5e-3, 1e-2), "Lyu 100/10": (1e-1, 1e-2)}
obs_all = {**li_obs, **lyu_obs}
say(f"{'curve':30s}" + "".join(f"{k:>16s}" for k in pairs))
say(f"{'observed':30s}" + "".join(f"{obs_all[k]:16.2f}" for k in pairs))
for nm, f in curves.items():
    vals = []
    for k, (c2, c1) in pairs.items():
        z2, z1 = f(c2), f(c1)
        vals.append(np.exp((z2 - z1) / KT) if np.isfinite(z1) and np.isfinite(z2) else np.nan)
    say(f"{nm:30s}" + "".join(f"{v:16.2f}" if np.isfinite(v) else f"{'outside data':>16s}" for v in vals))
say("Reading: ratios computed from zeta alone, no model, no fitting. Lyu's ratios are at 1 mg/L, so self-charging")
say("adds a little at 100 mM; treat them as approximate.")

# ------------------------------------------------------------------ 3. CR refit on all labs
say()
say("=" * 96)
say("3. CHARGE-REGULATED INTERFACE REFITTED ON ALL LABORATORIES (NaCl >= 0.1 mM) + Ca SHIFTS + ISOELECTRIC POINT")
say("=" * 96)


def native(phi, pH, p, ca_M=0.0):
    Ns, Koh, Kh, Kca = 10 ** p[0], 10 ** p[1], 10 ** p[2], 10 ** p[3]
    xoh = Koh * 10 ** -(14 - pH) * np.exp(-phi)
    xh = Kh * 10 ** -pH * np.exp(phi)
    xca = Kca * ca_M * np.exp(2 * phi) if ca_M > 0 else 0.0
    return F * Ns * (xoh * (1 - xca) - xh) / (1 + xoh * (1 + xca) + xh)


def surface(pH, p, nacl_M=0.0, cacl2_M=0.0, bg_M=0.0, C=0.0, K0=0.0, native_on=True):
    acid = 10 ** -pH + 10 ** -(14 - pH) + bg_M
    ions = [(+1, 1000 * (nacl_M + acid) + C), (-1, 1000 * (nacl_M + 2 * cacl2_M + acid) + C)]
    if cacl2_M > 0:
        ions.append((+2, 1000 * cacl2_M))

    def gam(phi):
        x = K0 * C * np.exp(-phi)
        return x / (1 + x / GM)

    def resid(phi):
        s2 = 2 * EPS * R * T * sum(c * np.expm1(z * phi) for z, c in ions)
        return np.sqrt(max(s2, 0.0)) * np.sign(phi) - (F * gam(phi) + (native(phi, pH, p, cacl2_M) if native_on else 0.0))
    phi = brentq(resid, -40, 45, xtol=1e-13, rtol=1e-12)
    return phi, gam(phi)


def zeta(pH, p, d_nm, **kw):
    """potential at the shear plane d_nm from the surface (Gouy-Chapman, symmetric 1:1 approx.), in mV"""
    phi0 = surface(pH, p, **kw)[0]
    if d_nm <= 0:
        return -KT * phi0
    I = kw.get("nacl_M", 0) + 3 * kw.get("cacl2_M", 0) + 10 ** -pH + 10 ** -(14 - pH) + kw.get("bg_M", 0)
    t = np.tanh(phi0 / 4) * np.exp(-kappa(I) * d_nm * 1e-9)
    return -KT * 4 * np.arctanh(t)


FIT = []
for pH in (5, 7, 9):
    FIT += [("Creux", pH, c, z) for c, z in CREUX[pH] if c >= 1e-4]
for pH in YANG:
    FIT += [("Yang", pH, c, z) for c, z in YANG[pH]]
FIT += [("Takahashi", 5.8, c, z) for c, z in TAKA[5.8] if c >= 1e-4]
FIT += [("Najafi", pH, c, z) for pH, c, z in NAJ]
SD = 4.0


def resid_all(x, d_nm):
    p = x[:4]
    r = [(zeta(pH, p, d_nm, nacl_M=c) - z) / SD for src, pH, c, z in FIT]
    for pH, ca, d in YCA:
        r.append((zeta(pH, p, d_nm, nacl_M=1e-2, cacl2_M=ca) - zeta(pH, p, d_nm, nacl_M=1e-2) - d) / 3.0)
    r.append(zeta(2.35, p, d_nm, nacl_M=1e-2) / 3.0)          # isoelectric point at pH 2.35 (Kelsall, Najafi)
    return np.array(r)


def fit_variant(d_nm, fix_ns=None):
    best = None
    lb, ub = [-9, 0, -4, -2], [-3, 14, 10, 10]
    for lNs in ((-7.5, -6.5, -5.5) if fix_ns is None else (fix_ns,)):
        for lK in (3, 6, 9):
            for lKh in (-1, 1, 3):
                x0 = [lNs, lK, lKh, 3.0]
                lo, hi = list(lb), list(ub)
                if fix_ns is not None:
                    lo[0], hi[0] = fix_ns - 1e-6, fix_ns + 1e-6
                try:
                    f = least_squares(lambda x: resid_all(x, d_nm), x0, bounds=(lo, hi))
                except Exception:
                    continue
                if best is None or f.cost < best.cost:
                    best = f
    return best


PJ_OLD = np.array([np.log10(0.0386e-6), 9.31, -3.00, 3.21])
variants = {"V0 previous joint (frozen, no refit)": (PJ_OLD, 0.0)}
for nm, d, fx in (("V1 refit, no shear plane", 0.0, None), ("V2 refit, shear plane 0.5 nm", 0.5, None),
                  ("V3 refit, shear plane 1.0 nm", 1.0, None),
                  ("V4 many weak sites (Ns 1/nm2 fixed)", 0.0, np.log10(1 / 6.022e5))):
    f = fit_variant(d, fx)
    variants[nm] = (f.x, d)

say(f"{'variant':38s}{'Ns /nm2':>9s}{'logKOH':>8s}{'logKH':>7s}{'logKCa':>8s}{'rms NaCl':>10s}{'rms Ca':>8s}{'iep':>6s}{'chi2':>8s}")
for nm, (p, d) in variants.items():
    r = resid_all(p, d)
    nN = len(FIT)
    rmsN = np.sqrt(np.mean((r[:nN] * SD) ** 2)); rmsC = np.sqrt(np.mean((r[nN:nN + 9] * 3) ** 2))
    try:
        iep = brentq(lambda pH: zeta(pH, p, d, nacl_M=1e-2), 0.5, 7)
    except ValueError:
        iep = np.nan
    say(f"{nm:38s}{10**p[0]*6.022e5:9.4f}{p[1]:8.2f}{p[2]:7.2f}{p[3]:8.2f}{rmsN:10.1f}{rmsC:8.1f}{iep:6.2f}{np.sum(r**2):8.1f}")
say(f"   ({len(FIT)} NaCl points from Creux, Yang, Takahashi, Najafi at 4 mV; 9 Ca shifts at 3 mV; iep 2.35 at 3 mV)")
say("Residuals by laboratory (mean model - observed, mV):")
for nm, (p, d) in variants.items():
    r = resid_all(p, d)[:len(FIT)] * SD
    labs = sorted(set(s for s, *_ in FIT))
    say(f"   {nm:38s}" + "  ".join(f"{lab} {np.mean([ri for ri, row in zip(r, FIT) if row[0]==lab]):+5.1f}" for lab in labs))

# --- blind tests for each variant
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


def Kcm(p, cmg, na_mM, K0, pH=7.0, ca_M=0.0):
    C = cmg / MW
    return surface(pH, p, nacl_M=na_mM / 1000, cacl2_M=ca_M, bg_M=2.5e-6, C=C, K0=K0)[1] / C * 100


aicc = lambda c2, k, n=6: c2 + 2 * k + 2 * k * (k + 1) / (n - k - 1)
say()
say("Blind tests (no PFAS data in the interface calibration; K0 refitted on Lyu's six transport points only):")
say(f"{'variant':38s}{'K0 cm':>8s}{'AICc':>7s}{'pH5':>6s}{'pH6':>6s}{'pH8':>6s}" + "".join(f"{n:>13s}" for n, *_ in RAT) + f"{'Li chi2':>9s}")
say(f"{'observed':38s}{'':8s}{'':7s}{kobs[5]/kobs[7]:6.2f}{kobs[6]/kobs[7]:6.2f}{kobs[8]/kobs[7]:6.2f}" +
    "".join(f"{li_k[a]/li_k[b]:13.2f}" for _, a, b in RAT))
SUMMARY = {}
for nm, (p, d) in variants.items():
    r = minimize_scalar(lambda lk: sum(((np.log10(Kcm(p, c, s, 10 ** lk)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA),
                        bounds=(-6, -1), method="bounded")
    K0 = 10 ** r.x
    kp = {pH: Kcm(p, 1.0, 10.0, K0, pH=pH) for pH, *_ in PHT}

    def kli(salt, I):
        C = 6.8e-3 / MW
        na = I / 1000 if salt == "NaCl" else 0.0
        ca = I / 3000 if salt == "CaCl2" else 0.0
        return surface(5.6, p, nacl_M=na, cacl2_M=ca, bg_M=2.5e-6, C=C, K0=K0)[1] / C * 100
    pr = {k: kli(*k) for k in LI}
    rv = [pr[a] / pr[b] for _, a, b in RAT]
    c2 = sum(((np.log10(v) - np.log10(li_k[a] / li_k[b])) / 0.08) ** 2 for v, (_, a, b) in zip(rv, RAT))
    SUMMARY[nm] = dict(K0=K0, aicc=aicc(r.fun, 1), c2=c2, rv=rv, ph=[kp[5] / kp[7], kp[6] / kp[7], kp[8] / kp[7]], p=p, d=d)
    say(f"{nm:38s}{K0*100:8.4f}{aicc(r.fun,1):7.1f}{kp[5]/kp[7]:6.2f}{kp[6]/kp[7]:6.2f}{kp[8]/kp[7]:6.2f}" +
        "".join(f"{v:13.2f}" for v in rv) + f"{c2:9.1f}")
say("   (reference: A self-charging AICc 20.3, Li chi2 81; B Le 2022 Li chi2 241)")

# ------------------------------------------------------------------ 4. low ionic strength
say()
say("=" * 96)
say("4. DISTILLED WATER: OBSERVED -35 TO -65 mV (Takahashi pH 5.8; Creux, Graciaa ~pH 7) VS EACH VARIANT")
say("=" * 96)
for nm, (p, d) in variants.items():
    vals = []
    for pH, bg in ((5.8, 2e-6), (7.0, 2e-6), (7.0, 6e-5)):
        vals.append(zeta(pH, p, d, nacl_M=0.0, bg_M=bg))
    say(f"{nm:38s} pH 5.8, 2 uM: {vals[0]:7.0f} mV   pH 7, 2 uM: {vals[1]:7.0f} mV   pH 7, 60 uM (air CO2): {vals[2]:7.0f} mV")
say("Observed: Takahashi -37 (pH 5.8), Creux -64 (pH 7), Graciaa -65 mV.")

# ------------------------------------------------------------------ 5. DoTAB reversal
say()
say("=" * 96)
say("5. KELSALL 1996: 1.5e-7 M DoTAB (cationic C12 surfactant) REVERSES THE BUBBLE CHARGE AT pH 6.9")
say("=" * 96)
C_dot = 1.5e-7 * 1000   # mol/m3
say("At reversal the total charge is zero, so phi = 0 and the DoTAB excess equals the native charge at zero potential:")
say("   Gamma_DoTAB = sigma_nat(phi=0) / F  and  K0_DoTAB = Gamma / C  (no fitting).")
for nm, s in SUMMARY.items():
    sig0 = native(0.0, 6.9, s["p"])
    K0d = sig0 / F / C_dot * 100
    say(f"{nm:38s} sigma_nat(0) {sig0:.2e} C/m2 -> K0_DoTAB needed {K0d:.4f} cm "
        f"({K0d/(s['K0']*100):.1f} x this variant's PFOA K0)")
say("Kelsall's own estimate used a DoTAB isotherm extrapolated from high concentration: Gamma 1.8e-4 umol/m2 at")
say(f"1.5e-7 M, i.e. K = {1.8e-10/C_dot*100:.1e} cm, and hence a charge of only 1.7e-5 C/m2.")

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.3))
labs = {"Creux 2007": "o", "Yang 2001": "s", "Takahashi 2005": "^", "Najafi 2007": "D", "Li & Somasundaran 1991*": "x",
        "Graciaa 1995": "*"}
for src, I, s in sig_pts:
    ax[0].loglog(I * 1000, s, labs[src], color="k" if not src.startswith("Li") else "0.6", mfc="none")
cc = np.logspace(-3.3, 2, 50)
ax[0].loglog(cc, 10 ** (icpt + slope * np.log10(cc / 1000)), "C0-", label=f"all labs: charge ~ c^{slope:.2f}")
for nm, col in (("V0 previous joint (frozen, no refit)", "C3"), ("V2 refit, shear plane 0.5 nm", "C2")):
    p, d = variants[nm]
    ax[0].loglog(cc, [abs(native(surface(7.0, p, nacl_M=c / 1000)[0], 7.0, p)) for c in cc], "--", color=col, label=nm[:22] + " (model charge)")
for src, m in labs.items():
    ax[0].plot([], [], m, color="k", mfc="none", label=src)
ax[0].set_xlabel("ionic strength (mM)"); ax[0].set_ylabel("charge implied by zeta (C/m2)"); ax[0].legend(fontsize=6)
ax[0].set_title("The bare-interface charge is regulated")
for src, pH, c, z in FIT:
    ax[1].semilogx(c * 1000, z, labs.get(src + {"Creux": " 2007", "Yang": " 2001", "Takahashi": " 2005", "Najafi": " 2007"}[src], "o"),
                   color={5: "C2", 5.6: "C2", 5.8: "C2", 6.3: "C0", 7: "C0", 7.0: "C0", 7.8: "C0", 8.5: "C3", 9: "C3", 9.0: "C3"}[pH], mfc="none")
p, d = variants["V2 refit, shear plane 0.5 nm"]
cc2 = np.logspace(-4, -0.9, 40)
for pH, col in ((5.6, "C2"), (7.0, "C0"), (9.0, "C3")):
    ax[1].semilogx(cc2 * 1000, [zeta(pH, p, d, nacl_M=c) for c in cc2], "-", color=col, label=f"V2 pH {pH}")
ax[1].set_xlabel("NaCl (mM)"); ax[1].set_ylabel("zeta (mV)"); ax[1].legend(fontsize=7); ax[1].set_title("All labs, NaCl >= 0.1 mM")
nmR = [r_[0] for r_ in RAT]; w = 0.16
ax[2].bar(np.arange(6) - 2 * w, [li_k[a] / li_k[b] for _, a, b in RAT], w, color="k", label="Li 2021 observed")
for i, (nm, col) in enumerate((("V0 previous joint (frozen, no refit)", "C3"), ("V1 refit, no shear plane", "C1"),
                               ("V2 refit, shear plane 0.5 nm", "C2"), ("V4 many weak sites (Ns 1/nm2 fixed)", "C4"))):
    ax[2].bar(np.arange(6) + (i - 1) * w, SUMMARY[nm]["rv"], w, color=col, label=nm[:28])
ax[2].set_xticks(np.arange(6)); ax[2].set_xticklabels(nmR, fontsize=7, rotation=20); ax[2].set_yscale("log")
ax[2].legend(fontsize=6); ax[2].set_title("Blind test on Li 2021")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig12_bubble_synthesis.png"), dpi=150)
open(os.path.join(HERE, "results_bubble_synthesis.txt"), "w", encoding="utf-8").write("\n".join(OUT))
