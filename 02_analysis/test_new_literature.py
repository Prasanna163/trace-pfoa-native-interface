"""
Blind tests of the frozen models on newly fetched literature (2026-11-13).

Frozen inputs (from model_freeze_analysis.py, NOT refitted here):
  CR native interface: Ns = 10**-7.49 mol/m2, log K_OH = 9.41, log K_H = -3.00 (calibrated on Creux 2007 only)
  PFOA K0: A 0.0038 cm, CR 0.0059 cm, CZ 0.0074 cm (fitted on Lyu 2018 / Lyu & Brusseau 2020 transport only)
  Le 2021 (B): Gmax 2.39 umol/m2, K 221,200, alpha 0.654.  Le 2022 (B, mixtures): Gmax 2.32, K1 283,314, K2 538,264,
  alpha1 0.6832, alpha2 0.3416 (read from Le 2022 Fig. 1).

New data (read from the PDFs in 01_literature/Computation; [fig] = read from figure, about +-3 mV):
  Yang et al. 2001, J. Colloid Interface Sci. 243, 128 (doi 10.1006/jcis.2001.7842)
     Fig. 5: bubble zeta vs pH at 1e-4..1e-1 M NaCl [fig]; Fig. 6: CaCl2 1e-5..1e-3 M in 1e-2 M NaCl [fig]
  Li et al. 2021, J. Hazard. Mater. 403, 123688 (doi 10.1016/j.jhazmat.2020.123688), Table 1 [text]
     PFOA 6.8 ug/L (trace, no co-surfactant), pH 5.6, Sw 0.64, NaCl or CaCl2 at ionic strength 1.5, 10, 30 mM.

Steps
  1. Zero-fit check of CR against Yang's NaCl zeta potentials (independent laboratory and method).
  2. Calibrate ONE new constant, Ca2+ binding to the interface, on Yang Fig. 6 (shifts relative to no Ca).
  3. Predict Li 2021: NaCl salt dependence, CaCl2 salt dependence, and Ca/Na at matched ionic strength.
Run: python test_new_literature.py -> results_new_literature.txt, fig10_new_literature.png
"""
import os
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
KT = 25.69
GM = 4e-6
MW = 414.07
P_NAT = np.array([np.log10(0.0322e-6), 9.41, -3.00])
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def sigma_oh(phi, pH, p=P_NAT):
    Ns, Koh, Kh = 10 ** p[0], 10 ** p[1], 10 ** p[2]
    aoh = 10 ** -(14 - pH) * np.exp(-phi); ah = 10 ** -pH * np.exp(phi)
    return Ns, Koh * aoh, Kh * ah


def native(phi, pH, ca_M=0.0, logKca=None):
    """Net native charge (C/m2, positive = negative surface). Optional Ca2+ binding competes for the same sites."""
    Ns, xoh, xh = sigma_oh(phi, pH)
    xca = 0.0 if (logKca is None or ca_M <= 0) else 10 ** logKca * ca_M * np.exp(2 * phi)
    den = 1 + xoh + xh + xca
    # a Ca2+ bound to a site neutralises one OH- site and adds +1 net (bound as Ca-OH+): charge -1+2 = +1
    return F * Ns * (xoh - xh - xca) / den


def grahame(phi, ions):
    s2 = 2 * EPS * R * T * sum(c * np.expm1(z * phi) for z, c in ions)
    return np.sqrt(max(s2, 0.0)) * np.sign(phi)


def surface(pH, nacl_M=0.0, cacl2_M=0.0, C_pfas=0.0, K0=0.0, native_on=True, logKca=None):
    """Solve for phi. Concentrations in mol/L for salts, mol/m3 for PFAS. Returns phi, Gamma."""
    acid = 10 ** -pH + 10 ** -(14 - pH)
    ions = [(+1, 1000 * (nacl_M + acid) + C_pfas), (-1, 1000 * (nacl_M + 2 * cacl2_M + acid) + C_pfas)]
    if cacl2_M > 0:
        ions.append((+2, 1000 * cacl2_M))

    def gam(phi):
        x = K0 * C_pfas * np.exp(-phi)
        return x / (1 + x / GM)

    def resid(phi):
        nat = native(phi, pH, cacl2_M, logKca) if native_on else 0.0
        return grahame(phi, ions) - (F * gam(phi) + nat)
    phi = brentq(resid, -30, 45, xtol=1e-13, rtol=1e-12)
    return phi, gam(phi)


# ============================================================ 1. Yang NaCl check
say("=" * 92)
say("1. ZERO-FIT CHECK: CR (calibrated on Creux 2007) AGAINST YANG 2001 NaCl BUBBLE ZETA POTENTIALS")
say("=" * 92)
YANG_NACL = {  # (pH): [(NaCl M, zeta mV)] read from the fitted curves of Yang Fig. 5
    5.6: [(1e-4, -38), (1e-3, -25), (1e-2, -20), (1e-1, -12)],
    7.0: [(1e-4, -47), (1e-3, -34), (1e-2, -27), (1e-1, -18)],
    9.0: [(1e-4, -57), (1e-3, -46), (1e-2, -37), (1e-1, -28)],
}
CREUX7 = {1e-4: -48, 1e-3: -38, 1e-2: -21, 3e-2: -14}
res = []
say(f"{'pH':>5s}{'NaCl M':>9s}{'Yang zeta':>11s}{'CR psi0':>9s}{'diff':>7s}")
for pH, rows in YANG_NACL.items():
    for c, z in rows:
        phi, _ = surface(pH, nacl_M=c)
        m = -KT * phi
        res.append(m - z)
        say(f"{pH:5.1f}{c:9.0e}{z:11.0f}{m:9.1f}{m-z:7.1f}")
res = np.array(res)
say(f"rms difference {np.sqrt(np.mean(res**2)):.1f} mV, mean bias {res.mean():+.1f} mV (positive = CR less negative), 12 points.")
say("For comparison, Creux and Yang at pH 7 directly: " +
    ", ".join(f"{c:g} M: {CREUX7[c]} vs {dict(YANG_NACL[7.0]).get(c, float('nan')):.0f}" for c in (1e-4, 1e-3, 1e-2)) + " mV.")
say("The two laboratories agree within about 6 mV up to 10 mM; at 0.1 M Yang's bubbles stay more negative (-18 mV)")
say("than Creux's trend implies (about -7 mV), and CR follows Creux there.")

# ============================================================ 2. calibrate Ca binding on Yang Fig. 6
say()
say("=" * 92)
say("2. ONE NEW CONSTANT: Ca2+ BINDING TO THE INTERFACE, FITTED TO YANG FIG. 6 (10 mM NaCl background)")
say("=" * 92)
line = {0: (5.0, 2.5, -6.33), 1e-5: (-4.0, 4.0, -5.5), 1e-4: (10.0, 2.6, -5.67), 1e-3: (8.0, 2.8, -3.93)}
zy = lambda ca, pH: line[ca][0] + line[ca][2] * (pH - line[ca][1])
CA_PTS = [(pH, ca, zy(ca, pH) - zy(0, pH)) for pH in (5.6, 7.0, 9.0) for ca in (1e-5, 1e-4, 1e-3)]
say("Observed shift of bubble zeta on adding CaCl2 (mV, read from the fitted lines of Fig. 6):")
say("   " + "; ".join(f"pH {pH}: " + ", ".join(f"{ca:g} M {d:+.1f}" for p2, ca, d in CA_PTS if p2 == pH) for pH in (5.6, 7.0, 9.0)))


def dzeta(pH, ca, lk):
    p0, _ = surface(pH, nacl_M=1e-2)
    p1, _ = surface(pH, nacl_M=1e-2, cacl2_M=ca, logKca=lk)
    return -KT * (p1 - p0)


def chi_ca(lk):
    return sum(((dzeta(pH, ca, lk) - d) / 3.0) ** 2 for pH, ca, d in CA_PTS)


c_diff = chi_ca(None)
r = minimize_scalar(chi_ca, bounds=(0, 8), method="bounded")
LKCA = r.x
say(f"Diffuse-layer screening only (no binding):  chi2 = {c_diff:.1f} over 9 shifts")
say(f"With Ca2+ binding, log K_Ca = {LKCA:.2f}:      chi2 = {r.fun:.1f}")
say(f"{'pH':>5s}{'CaCl2':>8s}{'observed':>10s}{'screening':>11s}{'binding':>9s}")
for pH, ca, d in CA_PTS:
    say(f"{pH:5.1f}{ca:8.0e}{d:10.1f}{dzeta(pH, ca, None):11.1f}{dzeta(pH, ca, LKCA):9.1f}")

# ============================================================ 3. predict Li 2021
say()
say("=" * 92)
say("3. BLIND PREDICTION OF LI 2021 (PFOA 6.8 ug/L, pH 5.6, no co-surfactant)")
say("=" * 92)
SW = 0.64
LI = {("NaCl", 1.5): (2.12, 1.03), ("NaCl", 10): (3.66, 1.06), ("NaCl", 30): (4.36, 1.03),
      ("CaCl2", 1.5): (3.55, 1.08), ("CaCl2", 10): (4.09, 1.12), ("CaCl2", 30): (4.73, 1.14)}
# interfacial term = R_unsat - 1 - (R_sat - 1)/Sw ; Li's own Rpre and K_ai give A_i/theta_w = 307 cm^-1
AI_TH = (1.64 - 1 - 0.03 / SW) / 0.00193
obsK = {k: (ru - 1 - (rs - 1) / SW) / AI_TH for k, (ru, rs) in LI.items()}
say(f"A_i/theta_w = {AI_TH:.0f} cm^-1, from Li's predicted R (1.64) and tension K_ai (0.00193 cm) at 1.5 mM NaCl;")
say(f"the same value follows from their 10 mM row ({(2.74 - 1 - 0.06/SW)/0.00536:.0f}), so the conversion is internally consistent.")
say("Measured K_i (cm): " + ", ".join(f"{s} {i:g} mM {v:.4f}" for (s, i), v in obsK.items()))
C68 = 6.8e-3 / MW


def K_pic(pic, salt, I_mM):
    na = I_mM / 1000 if salt == "NaCl" else 0.0
    ca = I_mM / 3000 if salt == "CaCl2" else 0.0
    if pic == "A":
        phi, g = surface(5.6, na, ca, C68, 0.0038e-2, native_on=False)
        return g / C68 * 100
    if pic == "C, screening only":
        phi, g = surface(5.6, na, ca, C68, 0.0059e-2)
        return g / C68 * 100
    if pic == "C, Ca binding":
        phi, g = surface(5.6, na, ca, C68, 0.0059e-2, logKca=LKCA)
        return g / C68 * 100
    if pic.startswith("B"):
        S = C68 / 1000
        if pic == "B, Le 2021" and salt == "CaCl2":
            return np.nan
        if salt == "NaCl":
            I = na + S; f1 = 10 ** (-0.5 * (np.sqrt(I) / (1 + np.sqrt(I)) - 0.2 * I))
            if pic == "B, Le 2021":
                return 2.39e-6 * 221200 * (f1 * (na + S)) ** 0.654 * 1e-3 * 100
            return 2.32e-6 * 283314 * (f1 * (na + S)) ** 0.6832 * 1e-3 * 100
        I = 3 * ca + S; sI = np.sqrt(I)
        f2 = 10 ** (-0.5 * 4 * (sI / (1 + sI) - 0.2 * I)); f1 = 10 ** (-0.5 * (sI / (1 + sI) - 0.2 * I))
        return 2.32e-6 * (283314 * (f1 * S) ** 0.6832 + 538264 * (f2 * ca) ** 0.3416) * 1e-3 * 100


PICS = ["A", "B, Le 2021", "B, Le 2022", "C, screening only", "C, Ca binding"]
pred = {p: {k: K_pic(p, *k) for k in LI} for p in PICS}
say()
say("Absolute K_i (cm). A and C use the K0 fitted to Lyu's transport data (pH 7, another sand), B the published values:")
say(f"{'condition':16s}{'observed':>10s}" + "".join(f"{p:>20s}" for p in PICS))
for k in LI:
    say(f"{k[0]+' '+str(k[1])+' mM':16s}{obsK[k]:10.4f}" + "".join(f"{pred[p][k]:20.4f}" for p in PICS))

ratios = [("NaCl 10/1.5", ("NaCl", 10), ("NaCl", 1.5)), ("NaCl 30/1.5", ("NaCl", 30), ("NaCl", 1.5)),
          ("CaCl2 30/1.5", ("CaCl2", 30), ("CaCl2", 1.5)), ("Ca/Na at 1.5", ("CaCl2", 1.5), ("NaCl", 1.5)),
          ("Ca/Na at 10", ("CaCl2", 10), ("NaCl", 10)), ("Ca/Na at 30", ("CaCl2", 30), ("NaCl", 30))]
SD = 0.08
say()
say(f"Ratios (independent of the K0 and A_i calibration). chi2 uses {SD} log10 units per ratio.")
say(f"{'ratio':16s}{'observed':>10s}" + "".join(f"{p:>20s}" for p in PICS))
chi = {p: 0.0 for p in PICS}
cnt = {p: 0 for p in PICS}
for name, a, b in ratios:
    o = obsK[a] / obsK[b]
    row = []
    for p in PICS:
        v = pred[p][a] / pred[p][b]
        row.append(v)
        if np.isfinite(v):
            chi[p] += ((np.log10(v) - np.log10(o)) / SD) ** 2; cnt[p] += 1
    say(f"{name:16s}{o:10.2f}" + "".join(f"{v:20.2f}" for v in row))
say(f"{'chi2 (n ratios)':16s}{'':10s}" + "".join(f"{chi[p]:13.1f} ({cnt[p]})  " for p in PICS))
say("None of these pictures was fitted to Li 2021. The only constant fitted in this script is the Ca2+ binding")
say("constant, and it was fitted to Yang's bubble zeta potentials, not to PFAS data.")

# ============================================================ figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
for pH, col in ((5.6, "C2"), (7.0, "C0"), (9.0, "C3")):
    cs = np.array([c for c, z in YANG_NACL[pH]]); zs = [z for c, z in YANG_NACL[pH]]
    ax[0].semilogx(cs * 1000, zs, "o", color=col, label=f"Yang 2001, pH {pH}")
    cc = np.logspace(-1, 2.2, 40)
    ax[0].semilogx(cc, [-KT * surface(pH, nacl_M=c / 1000)[0] for c in cc], "-", color=col)
ax[0].set_xlabel("NaCl (mM)"); ax[0].set_ylabel("potential (mV)"); ax[0].legend(fontsize=7)
ax[0].set_title("Zero-fit check: model calibrated on Creux vs Yang data")
x = np.arange(len(CA_PTS))
ax[1].plot(x, [d for *_, d in CA_PTS], "ks", label="Yang 2001, observed")
ax[1].plot(x, [dzeta(pH, ca, None) for pH, ca, d in CA_PTS], "C3o", label="screening only")
ax[1].plot(x, [dzeta(pH, ca, LKCA) for pH, ca, d in CA_PTS], "C0^", label=f"Ca binding, log K = {LKCA:.1f}")
ax[1].set_xticks(x); ax[1].set_xticklabels([f"pH{pH}\n{ca:.0e}" for pH, ca, d in CA_PTS], fontsize=6)
ax[1].set_ylabel("zeta shift on adding CaCl2 (mV)"); ax[1].legend(fontsize=7); ax[1].set_title("Calcium calibration")
names = [n for n, *_ in ratios]
w = 0.14
for i, p in enumerate(["obs"] + PICS):
    vals = [obsK[a] / obsK[b] if p == "obs" else pred[p][a] / pred[p][b] for n, a, b in ratios]
    ax[2].bar(np.arange(len(ratios)) + (i - 2.5) * w, vals, w, label="observed" if p == "obs" else p,
              color="k" if p == "obs" else f"C{i}")
ax[2].set_xticks(np.arange(len(ratios))); ax[2].set_xticklabels(names, fontsize=7, rotation=20)
ax[2].set_yscale("log"); ax[2].set_ylabel("ratio of K_i"); ax[2].legend(fontsize=6)
ax[2].set_title("Blind test: Li 2021, trace PFOA (6.8 ug/L)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig10_new_literature.png"), dpi=150)
open(os.path.join(HERE, "results_new_literature.txt"), "w", encoding="utf-8").write("\n".join(OUT))
