"""
Joint recalibration of the native air-water interface on TWO bubble datasets, with Ca2+ binding as surface complexation.

Native interface (CR2): N_s sites; OH- binds (K_OH); H3O+ binds (K_H); Ca2+ binds to an OH-occupied site forming
S-OH-Ca+ (K_Ca, surface complexation, so Ca2+ binding grows with pH as observed by Yang 2001).
   sigma_nat = F N_s [x_OH (1 - x_Ca) - x_H] / [1 + x_OH (1 + x_Ca) + x_H]
   x_OH = K_OH a_OH e^(-phi), x_H = K_H a_H e^(phi), x_Ca = K_Ca a_Ca e^(2 phi)
Data (all bubble zeta potentials, read from figures, +-3 mV):
   Creux 2007 Figs. 3-5 (NaCl, pH 5/7/9; 21 points; own background electrolyte fitted)
   Yang 2001 Fig. 5 (NaCl 1e-3..1e-1 M at pH 5.6/7/9; 9 points; 1e-4 M omitted, background unknown)
   Yang 2001 Fig. 6 (CaCl2 1e-5..1e-3 M in 10 mM NaCl; 9 shifts)
Then, with NO PFAS data used in the calibration:
   - refit only K0 on the six Lyu transport points (as before)
   - repeat the out-of-sample pH test (Lyu & Brusseau 2020)
   - repeat the blind prediction of Li et al. 2021 (trace PFOA, NaCl and CaCl2)
Run: python recalibrate_joint.py -> results_recalibrate_joint.txt, fig11_recalibrated.png
"""
import os
import numpy as np
from scipy.optimize import brentq, least_squares, minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
KT, GM, MW = 25.69, 4e-6, 414.07
OUT = []


def say(s=""):
    print(s); OUT.append(s)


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
        lhs = np.sqrt(max(s2, 0.0)) * np.sign(phi)
        return lhs - (F * gam(phi) + (native(phi, pH, p, cacl2_M) if native_on else 0.0))
    phi = brentq(resid, -30, 45, xtol=1e-13, rtol=1e-12)
    return phi, gam(phi)


CREUX = {5: [(1e-7, -38), (1e-5, -31), (1e-4, -26), (1e-3, -17), (1e-2, -12)],
         7: [(1e-7, -64), (1e-6, -63), (4.5e-6, -61), (1e-5, -59), (6.6e-5, -52), (1e-4, -48), (3e-4, -44),
             (1e-3, -38), (5e-3, -25), (2.8e-2, -14)],
         9: [(1e-7, -70), (1e-6, -68), (1e-5, -60), (1e-4, -52), (1e-3, -32), (1e-2, -20)]}
YANG = {5.6: [(1e-3, -25), (1e-2, -20), (1e-1, -12)], 7.0: [(1e-3, -34), (1e-2, -27), (1e-1, -18)],
        9.0: [(1e-3, -46), (1e-2, -37), (1e-1, -28)]}
line = {0: (5.0, 2.5, -6.33), 1e-5: (-4.0, 4.0, -5.5), 1e-4: (10.0, 2.6, -5.67), 1e-3: (8.0, 2.8, -3.93)}
zy = lambda ca, pH: line[ca][0] + line[ca][2] * (pH - line[ca][1])
YCA = [(pH, ca, zy(ca, pH) - zy(0, pH)) for pH in (5.6, 7.0, 9.0) for ca in (1e-5, 1e-4, 1e-3)]


def residuals(x, which):
    p = x[:4]; bgC = 10 ** x[4]
    r = []
    if "creux" in which:
        for pH, rows in CREUX.items():
            for c, z in rows:
                r.append((-KT * surface(pH, p, nacl_M=c, bg_M=bgC)[0] - z) / 3.0)
    if "yang" in which:
        for pH, rows in YANG.items():
            for c, z in rows:
                r.append((-KT * surface(pH, p, nacl_M=c)[0] - z) / 3.0)
    if "ca" in which:
        for pH, ca, d in YCA:
            p0 = surface(pH, p, nacl_M=1e-2)[0]; p1 = surface(pH, p, nacl_M=1e-2, cacl2_M=ca)[0]
            r.append((-KT * (p1 - p0) - d) / 3.0)
    return np.array(r)


def calibrate(which):
    best = None
    for lNs in (-7.5, -6.5, -5.5):
        for lK in (5, 7, 9):
            for lKca in (2, 4):
                x0 = [lNs, lK, 0.0, lKca, -3.5]
                try:
                    f = least_squares(lambda x: residuals(x, which), x0,
                                      bounds=([-9, 0, -3, -2, -6], [-3, 14, 8, 10, -1]))
                except Exception:
                    continue
                if best is None or f.cost < best.cost:
                    best = f
    return best


say("=" * 92)
say("1. NATIVE INTERFACE CALIBRATED ON BOTH BUBBLE DATASETS (Creux 2007 + Yang 2001), Ca2+ as surface complexation")
say("=" * 92)
fits = {}
for label, which in (("Creux only (+Yang Ca shifts)", ("creux", "ca")), ("Creux + Yang (joint)", ("creux", "yang", "ca"))):
    f = calibrate(which)
    fits[label] = f
    x = f.x
    rC = residuals(x, ("creux",)) * 3; rY = residuals(x, ("yang",)) * 3; rCa = residuals(x, ("ca",)) * 3
    say(f"{label}: Ns {10**x[0]*1e6:.4f} umol/m2 ({10**x[0]*6.022e5:.4f} /nm2), log K_OH {x[1]:.2f}, log K_H {x[2]:.2f}, "
        f"log K_Ca {x[3]:.2f}, Creux background {10**x[4]*1e6:.0f} uM")
    say(f"   rms: Creux {np.sqrt(np.mean(rC**2)):.1f} mV (21), Yang NaCl {np.sqrt(np.mean(rY**2)):.1f} mV (9), "
        f"Yang Ca shifts {np.sqrt(np.mean(rCa**2)):.1f} mV (9)")
PJ = fits["Creux + Yang (joint)"].x[:4]
say()
say("Joint model, bare-interface potential (mV) and native charge (C/m2) at pH 7:")
for c in (1e-3, 1e-2, 3e-2, 1e-1):
    phi = surface(7.0, PJ, nacl_M=c)[0]
    say(f"   NaCl {c*1000:6.0f} mM: psi {-KT*phi:6.1f} mV, charge {native(phi, 7.0, PJ):.4f} C/m2")
say("Ca shifts (observed / joint model), mV: " + "; ".join(
    f"pH {pH} {ca:g} M {d:+.1f}/{-KT*(surface(pH, PJ, nacl_M=1e-2, cacl2_M=ca)[0]-surface(pH, PJ, nacl_M=1e-2)[0]):+.1f}"
    for pH, ca, d in YCA))

# ------------------------------------------------------------------ 2. transport refit and pH test
say()
say("=" * 92)
say("2. LYU TRANSPORT DATA (refit K0 only) AND THE OUT-OF-SAMPLE pH TEST, WITH THE JOINT INTERFACE")
say("=" * 92)
DATA = [(1.0, 10.0, 0.0021, 0.05), (0.1, 10.0, 0.0027, 0.05), (0.01, 10.0, 0.0040, 0.05),
        (1.0, 1.0, 0.0021 * 0.08 / 0.56, 0.30), (1.0, 5.0, 0.0021 * 0.23 / 0.56, 0.10), (1.0, 100.0, 0.0021 * 0.84 / 0.56, 0.05)]


def Kcm(cmg, na_mM, K0, p=PJ, pH=7.0, native_on=True, ca_M=0.0):
    C = cmg / MW
    g = surface(pH, p, nacl_M=na_mM / 1000, cacl2_M=ca_M, bg_M=2.5e-6, C=C, K0=K0, native_on=native_on)[1]
    return g / C * 100


def chi(K0, native_on=True):
    return sum(((np.log10(Kcm(c, s, K0, native_on=native_on)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA)


r = minimize_scalar(lambda lk: chi(10 ** lk), bounds=(-6, -1), method="bounded")
K0J = 10 ** r.x
n = 6; aicc = lambda c2, k: c2 + 2 * k + 2 * k * (k + 1) / (n - k - 1)
say(f"Joint-interface model: K0 = {K0J*100:.4f} cm, chi2 = {r.fun:.2f}, AICc = {aicc(r.fun,1):.2f}")
say("   (earlier: CR on Creux alone AICc 14.2; A self-charging 20.3; Le published 115)")
say("   point predictions (cm): " + ", ".join(f"{Kcm(c, s, K0J):.5f}/{k:.5f}" for c, s, k, sd in DATA) + "  (model/observed)")
PH = [(5, 0.63, 0.74), (6, 0.47, 0.78), (7, 0.48, 0.76), (8, 0.42, 0.77)]
kobs = {pH: aw * sw / (1 - sw) for pH, aw, sw in PH}
kp = {pH: Kcm(1.0, 10.0, K0J, pH=pH) for pH, *_ in PH}
say("pH test, K relative to pH 7 (observed, saturation-corrected / joint model): " +
    ", ".join(f"pH {pH} {kobs[pH]/kobs[7]:.2f}/{kp[pH]/kp[7]:.2f}" for pH, *_ in PH))

# ------------------------------------------------------------------ 3. Li 2021 blind prediction
say()
say("=" * 92)
say("3. LI 2021 BLIND PREDICTION WITH THE JOINT INTERFACE (PFOA 6.8 ug/L, pH 5.6, Sw 0.64)")
say("=" * 92)
SW = 0.64
LI = {("NaCl", 1.5): (2.12, 1.03), ("NaCl", 10): (3.66, 1.06), ("NaCl", 30): (4.36, 1.03),
      ("CaCl2", 1.5): (3.55, 1.08), ("CaCl2", 10): (4.09, 1.12), ("CaCl2", 30): (4.73, 1.14)}
AI_TH = (1.64 - 1 - 0.03 / SW) / 0.00193
obs = {k: (ru - 1 - (rs - 1) / SW) / AI_TH for k, (ru, rs) in LI.items()}


def K_li(salt, I_mM, p=PJ, K0=None, native_on=True):
    K0 = K0J if K0 is None else K0
    C = 6.8e-3 / MW
    na = I_mM / 1000 if salt == "NaCl" else 0.0
    ca = I_mM / 3000 if salt == "CaCl2" else 0.0
    g = surface(5.6, p, nacl_M=na, cacl2_M=ca, bg_M=2.5e-6, C=C, K0=K0, native_on=native_on)[1]
    return g / C * 100


predJ = {k: K_li(*k) for k in LI}
ratios = [("NaCl 10/1.5", ("NaCl", 10), ("NaCl", 1.5)), ("NaCl 30/1.5", ("NaCl", 30), ("NaCl", 1.5)),
          ("CaCl2 30/1.5", ("CaCl2", 30), ("CaCl2", 1.5)), ("Ca/Na at 1.5", ("CaCl2", 1.5), ("NaCl", 1.5)),
          ("Ca/Na at 10", ("CaCl2", 10), ("NaCl", 10)), ("Ca/Na at 30", ("CaCl2", 30), ("NaCl", 30))]
prev = {"A": [1.02, 1.02, 1.02, 1.00, 1.00, 1.00], "B Le 2022": [3.51, 7.13, 2.36, 11.69, 5.87, 3.87],
        "C Creux-only, screening": [1.78, 2.14, 1.87, 1.16, 1.03, 1.01]}
say(f"{'ratio':16s}{'observed':>10s}{'C joint':>10s}" + "".join(f"{k:>26s}" for k in prev))
c2 = {"C joint": 0.0}; c2.update({k: 0.0 for k in prev})
for i, (nm, a, b) in enumerate(ratios):
    o = obs[a] / obs[b]; v = predJ[a] / predJ[b]
    c2["C joint"] += ((np.log10(v) - np.log10(o)) / 0.08) ** 2
    for k in prev:
        c2[k] += ((np.log10(prev[k][i]) - np.log10(o)) / 0.08) ** 2
    say(f"{nm:16s}{o:10.2f}{v:10.2f}" + "".join(f"{prev[k][i]:26.2f}" for k in prev))
say(f"{'chi2 (6 ratios)':16s}{'':10s}{c2['C joint']:10.1f}" + "".join(f"{c2[k]:26.1f}" for k in prev))
say("Absolute K_i (cm), observed / joint model: " + ", ".join(f"{s} {i:g} {obs[(s,i)]:.4f}/{predJ[(s,i)]:.4f}" for (s, i) in LI))

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
cc = np.logspace(-4, 2.2, 50)
for pH, col in ((5, "C2"), (7, "C0"), (9, "C3")):
    rows = np.array(CREUX[pH]); ax[0].semilogx(rows[:, 0] * 1000, rows[:, 1], "o", color=col, label=f"Creux pH {pH}")
    ax[0].semilogx(cc, [-KT * surface(pH, PJ, nacl_M=c / 1000, bg_M=10 ** fits['Creux + Yang (joint)'].x[4])[0] for c in cc], "-", color=col)
for pH, col in ((5.6, "C2"), (7.0, "C0"), (9.0, "C3")):
    rows = np.array(YANG[pH]); ax[0].semilogx(rows[:, 0] * 1000, rows[:, 1], "s", mfc="none", color=col, label=f"Yang pH {pH}")
    ax[0].semilogx(cc, [-KT * surface(pH, PJ, nacl_M=c / 1000)[0] for c in cc], "--", color=col)
ax[0].set_xlabel("NaCl (mM)"); ax[0].set_ylabel("bubble potential (mV)"); ax[0].legend(fontsize=6, ncol=2)
ax[0].set_title("Joint calibration on two bubble datasets")
x = np.arange(len(YCA))
ax[1].plot(x, [d for *_, d in YCA], "ks", label="Yang 2001 observed")
ax[1].plot(x, [-KT * (surface(pH, PJ, nacl_M=1e-2, cacl2_M=ca)[0] - surface(pH, PJ, nacl_M=1e-2)[0]) for pH, ca, d in YCA], "C0^", label="joint model")
ax[1].set_xticks(x); ax[1].set_xticklabels([f"pH{pH}\n{ca:.0e}" for pH, ca, d in YCA], fontsize=6)
ax[1].set_ylabel("zeta shift on adding CaCl2 (mV)"); ax[1].legend(fontsize=7); ax[1].set_title("Ca2+ as surface complexation")
nm = [r_[0] for r_ in ratios]; w = 0.2
ax[2].bar(np.arange(6) - 1.5 * w, [obs[a] / obs[b] for _, a, b in ratios], w, color="k", label="observed (Li 2021)")
ax[2].bar(np.arange(6) - 0.5 * w, [predJ[a] / predJ[b] for _, a, b in ratios], w, color="C0", label="C joint (blind)")
ax[2].bar(np.arange(6) + 0.5 * w, prev["B Le 2022"], w, color="C1", label="B Le 2022")
ax[2].bar(np.arange(6) + 1.5 * w, prev["A"], w, color="C3", label="A")
ax[2].set_xticks(np.arange(6)); ax[2].set_xticklabels(nm, fontsize=7, rotation=20); ax[2].set_yscale("log")
ax[2].set_ylabel("ratio of K_i"); ax[2].legend(fontsize=7); ax[2].set_title("Blind test on trace PFOA")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig11_recalibrated.png"), dpi=150)
open(os.path.join(HERE, "results_recalibrate_joint.txt"), "w", encoding="utf-8").write("\n".join(OUT))
