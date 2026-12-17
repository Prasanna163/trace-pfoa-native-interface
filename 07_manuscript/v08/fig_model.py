"""
Model figures for manuscript v0.3 (computed from the charge-regulated interface model; no hard-coded model output
except the profile scans and the power tables, which are copied from the analysis results files named below).
Run from this folder:  python fig_model.py
Writes figures/fig3_bubbles.pdf ... fig8_regimes.pdf and numbers_v03.txt (all numbers quoted in the text).
"""
import os
import sys
import numpy as np
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
AN = os.path.join(HERE, "..", "..", "02_analysis")
src = open(os.path.join(AN, "regulated_interface.py"), encoding="utf-8").read()
exec(src.split('say("=" * 100)')[0])          # physics: native, solve, zeta; data: CREUX, YANG, TAKA, NAJ, DATA, PHT, LI, ...
FIG = os.path.join(HERE, "figures"); os.makedirs(FIG, exist_ok=True)
NUM = []


def note(s):
    print(s); NUM.append(s)


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.linewidth": 0.7, "axes.labelsize": 8.5,
                     "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
                     "xtick.direction": "out", "ytick.direction": "out", "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300, "pdf.fonttype": 42})
OI = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442",
      "blue": "#0072B2", "verm": "#D55E00", "purple": "#CC79A7", "grey": "#8C8C8C"}
MEM = {"E1": (0.0188, 9.40, 0.12, 3.51), "E2": (0.0281, 8.74, -0.47, 3.07),
       "E3": (0.0395, 7.80, -0.38, 2.81), "E4": (0.0238, 8.52, 0.49, 3.35)}
MLAB = {"E1": "fit to Creux", "E2": "fit to Yang", "E3": "fit to Takahashi + Najafi", "E4": "fit to all laboratories"}
MCOL = {"E1": OI["blue"], "E2": OI["verm"], "E3": OI["green"], "E4": OI["black"]}
BG = 2.5e-6


def pm(v, scale=1.0):
    return {"Ns": scale * v[0] / 6.022e5, "Koh": 10 ** v[1], "Kh": 10 ** v[2], "Kca": 10 ** v[3], "m": 1.0, "CS": np.inf}


P = {k: pm(v) for k, v in MEM.items()}
PA = {"Ns": 0.0, "Koh": 1.0, "Kh": 1.0, "Kca": 1.0, "m": 1.0, "CS": np.inf}   # picture A: no native charge


def phi(p, pH, nacl=0.0, cacl2=0.0, C=0.0, K0=0.0):
    return solve(pH, p, nacl_M=nacl, cacl2_M=cacl2, bg_M=BG, C=C, K0=K0)[1]


def Kcm7(p, cmg, na_mM, K0, pH=7.0, ca_M=0.0):
    C = cmg / MW
    return solve(pH, p, nacl_M=na_mM / 1000, cacl2_M=ca_M, bg_M=BG, C=C, K0=K0)[2] / C * 100


def fitK0(p):
    r = minimize_scalar(lambda lk: sum(((np.log10(Kcm7(p, c, s, 10 ** lk)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA),
                        bounds=(-6, -1), method="bounded")
    return 10 ** r.x, r.fun


def davies_f(I):
    s = np.sqrt(I); return 10 ** (-0.5 * (s / (1 + s) - 0.2 * I))


# ---------------------------------------------------------------- picture B (Le 2021, PFOA-Na)
GMAX, KLE, ALPHA = 2.39e-6, 221200.0, 0.654


def KB(cmg, na_mM, scale=1.0, alpha=ALPHA):
    S = cmg / MW / 1000.0                       # mol/L
    cna = na_mM / 1000 + S + BG
    f = davies_f(cna)
    x = scale * KLE * (f * cna) ** alpha
    return GMAX * x / (1 + x * f * S) * 1e-3 * 100   # cm


# =================================================================== fits used in several figures
K0 = {}
for k, p in P.items():
    K0[k], c2 = fitK0(p)
    note(f"K0 {k}: {K0[k]*100:.4f} cm  chi2 {c2:.2f}  AICc {aicc(c2,1):.1f}")
K0A, c2A = fitK0(PA)
note(f"K0 A: {K0A*100:.4f} cm  chi2 {c2A:.2f}  AICc {aicc(c2A,1):.1f}")
rB = minimize_scalar(lambda ls: sum(((np.log10(KB(c, s, 10 ** ls)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA),
                     bounds=(-3, 3), method="bounded")
SB = 10 ** rB.x
note(f"B K-refit scale {SB:.3f}  chi2 {rB.fun:.2f}  AICc {aicc(rB.fun,1):.1f}")
c2Bpub = sum(((np.log10(KB(c, s)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA)
note(f"B published chi2 {c2Bpub:.2f}")

# =================================================================== Fig 3: bubbles from five laboratories
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.55), constrained_layout=True)
cs = np.logspace(-5, -0.7, 60)
for k, p in P.items():
    ax[0].plot(cs * 1e3, [-KT * phi(p, 7.0, c) for c in cs], color=MCOL[k], lw=1.1, label=MLAB[k])
    ax[1].plot(cs * 1e3, [-KT * phi(p, 5.7, c) for c in cs], color=MCOL[k], lw=1.1)
mk = dict(ms=4, mew=0.7, ls="none")
ax[0].plot([c * 1e3 for c, z in CREUX[7] if c >= 1e-5], [z for c, z in CREUX[7] if c >= 1e-5], "o", mfc="white", mec=OI["blue"], label="Creux 2007, pH 7", **mk)
ax[0].plot([c * 1e3 for c, z in YANG[7.0]], [z for c, z in YANG[7.0]], "s", mfc="white", mec=OI["verm"], label="Yang 2001, pH 7", **mk)
ax[0].plot([10], [-27], "D", mfc="white", mec=OI["green"], label="Najafi 2007, pH 7.8", **mk)
ax[1].plot([c * 1e3 for c, z in CREUX[5] if c >= 1e-5], [z for c, z in CREUX[5] if c >= 1e-5], "o", mfc="white", mec=OI["blue"], label="Creux 2007, pH 5", **mk)
ax[1].plot([c * 1e3 for c, z in YANG[5.6]], [z for c, z in YANG[5.6]], "s", mfc="white", mec=OI["verm"], label="Yang 2001, pH 5.6", **mk)
ax[1].plot([c * 1e3 for c, z in TAKA if c > 0], [z for c, z in TAKA if c > 0], "^", mfc="white", mec=OI["green"], label="Takahashi 2005, pH 5.8", **mk)
ax[1].plot([10], [-20], "D", mfc="white", mec=OI["green"], label="Najafi 2007, pH 6.3", **mk)
for a, t in zip(ax[:2], ("a  pH 7", "b  pH 5.6 to 5.8")):
    a.set_xscale("log"); a.set_xlabel("NaCl (mM)"); a.set_ylim(-75, 0); a.set_xlim(0.01, 200)
    a.set_title(t, loc="left", fontweight="bold", fontsize=8.5)
ax[0].set_ylabel(r"$\zeta$ (mV)")
h, l = ax[0].get_legend_handles_labels()
ax[0].legend(h[4:], l[4:], loc="lower right", fontsize=5.8, handlelength=1.2)
ax[1].legend(loc="lower right", fontsize=5.8, handlelength=1.2)


def grahame_sigma(z_mV, c_M):
    return np.sqrt(8 * EPS * R * T * 1000 * c_M) * np.sinh(abs(z_mV) / KT / 2)


pts = []
for c, z in CREUX[7]:
    if c >= 1e-4: pts.append((c, grahame_sigma(z, c + BG), "o", OI["blue"]))
for c, z in YANG[7.0]: pts.append((c, grahame_sigma(z, c), "s", OI["verm"]))
for c, z in TAKA:
    cc = c if c > 0 else 2e-6
    pts.append((cc, grahame_sigma(z, cc), "^", OI["green"]))
pts.append((1e-2, grahame_sigma(-27, 1e-2), "D", OI["green"])); pts.append((1e-2, grahame_sigma(-20, 1e-2), "D", OI["green"]))
pts.append((2.5e-6, grahame_sigma(-65, 2.5e-6), "v", OI["purple"]))
for c, s, m, col in pts:
    ax[2].plot(c * 1e3, s, m, mfc="white", mec=col, **mk)
xx = np.array([c for c, *_ in pts]); yy = np.array([s for _, s, *_ in pts])
slope, icpt = np.polyfit(np.log(xx), np.log(yy), 1)
note(f"Fig3: Grahame charge vs c, all labs: slope {slope:.3f} over {xx.min()*1e3:.4f}-{xx.max()*1e3:.0f} mM, n={len(xx)}")
cg = np.logspace(-6, -0.7, 50)
ax[2].plot(cg * 1e3, np.exp(icpt) * cg ** slope, color=OI["grey"], lw=0.8, ls="--", label=fr"fit, slope {slope:.2f}")
ax[2].plot(cg * 1e3, np.exp(icpt) * cg ** slope * 0 + np.exp(icpt) * 1e-3 ** slope * (cg / 1e-3) ** (1 / 3), color=OI["orange"], lw=0.8, ls=":", label="slope 1/3 (unsaturated sites)")
for k, p in P.items():
    ax[2].plot(cg * 1e3, [native(phi(p, 7.0, c), 7.0, p) for c in cg], color=MCOL[k], lw=1.0)
ax[2].set_xscale("log"); ax[2].set_yscale("log"); ax[2].set_xlabel("NaCl (mM)")
ax[2].set_ylabel(r"diffuse charge $|\sigma_d|$ (C m$^{-2}$)")
ax[2].set_title("c  implied diffuse charge", loc="left", fontweight="bold", fontsize=8.5)
h2, l2 = ax[2].get_legend_handles_labels()
ax[2].legend(h[:4] + h2, l[:4] + l2, loc="upper left", fontsize=5.4, handlelength=1.4)
fig.savefig(os.path.join(FIG, "fig3_bubbles.pdf")); plt.close(fig)
for k, p in P.items():
    sg = [native(phi(p, 7.0, c), 7.0, p) for c in (1e-4, 1e-1)]
    note(f"Fig3: {k} model charge slope 0.1-100 mM pH 7: {np.log(sg[1]/sg[0])/np.log(1000):.3f};  zeta at 2.5 uM pH 7 {-KT*phi(p,7.0,0.0):.0f} mV")

# =================================================================== Fig 5: blind tests on PFAS data
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)
na = np.logspace(-0.3, 2.2, 40)
cm_ = np.logspace(-2.3, 0.3, 30)
band_na = np.array([[Kcm7(p, 1.0, s, K0[k]) for s in na] for k, p in P.items()])
band_cm = np.array([[Kcm7(p, c, 10.0, K0[k]) for c in cm_] for k, p in P.items()])
ax[0].fill_between(na, band_na.min(0), band_na.max(0), color=OI["blue"], alpha=0.25, lw=0, label="native charge (four calibrations)")
ax[0].plot(na, [Kcm7(PA, 1.0, s, K0A) for s in na], color=OI["grey"], lw=1.1, label="self-charging")
ax[0].plot(na, [KB(1.0, s, SB) for s in na], color=OI["verm"], lw=1.1, ls="--", label=r"mass action, $\alpha$ = 0.654")
ax[1].fill_between(cm_, band_cm.min(0), band_cm.max(0), color=OI["blue"], alpha=0.25, lw=0)
ax[1].plot(cm_, [Kcm7(PA, c, 10.0, K0A) for c in cm_], color=OI["grey"], lw=1.1)
ax[1].plot(cm_, [KB(c, 10.0, SB) for c in cm_], color=OI["verm"], lw=1.1, ls="--")
sal = [(s, k, sd) for c, s, k, sd in DATA if c == 1.0]
con = [(c, k, sd) for c, s, k, sd in DATA if s == 10.0]
ax[0].errorbar([s for s, *_ in sal], [k for _, k, _ in sal], yerr=[[k * (1 - 10 ** -sd) for _, k, sd in sal], [k * (10 ** sd - 1) for _, k, sd in sal]],
               fmt="o", ms=4, mfc="white", mec="k", ecolor="k", elinewidth=0.6, capsize=1.5, label="Lyu & Brusseau 2020")
ax[1].errorbar([c for c, *_ in con], [k for _, k, _ in con], yerr=[[k * (1 - 10 ** -sd) for _, k, sd in con], [k * (10 ** sd - 1) for _, k, sd in con]],
               fmt="o", ms=4, mfc="white", mec="k", ecolor="k", elinewidth=0.6, capsize=1.5)
for a in ax[:2]:
    a.set_xscale("log"); a.set_yscale("log"); a.set_ylabel(r"$K_\mathrm{i}$ (cm)")
ax[0].set_xlabel("NaCl (mM), PFOA 1 mg L$^{-1}$"); ax[1].set_xlabel("PFOA (mg L$^{-1}$), 10 mM NaCl")
ax[0].set_title("a  salt series", loc="left", fontweight="bold", fontsize=8.5)
ax[1].set_title("b  concentration series", loc="left", fontweight="bold", fontsize=8.5)
ax[0].legend(loc="upper left", fontsize=6)
# Li 2021 ratios (pH 5.6): observed vs pictures
names = [n for n, *_ in RAT]
obs = [li_k[a] / li_k[b] for _, a, b in RAT]


def li_ratios(p, K0_, pH=5.6):
    out = {}
    for salt, I in LI:
        nacl = I / 1000 if salt == "NaCl" else 0.0
        ca = I / 3000 if salt == "CaCl2" else 0.0
        C = 6.8e-3 / MW
        out[(salt, I)] = solve(pH, p, nacl_M=nacl, cacl2_M=ca, bg_M=BG, C=C, K0=K0_)[2] / C
    return [out[a] / out[b] for _, a, b in RAT]


Bli = [3.51, 7.13, 2.36, 11.7, 5.87, 3.87]       # Le 2022 mixed-salt parameters (computed in the phase-2 analysis)
Ali = li_ratios(PA, K0A)
y = np.arange(len(names))[::-1]
ax[2].plot(obs, y, "o", ms=5, mfc="k", mec="k", label="measured (Li et al. 2021)", zorder=5)
ax[2].plot(Ali, y, "|", ms=8, mew=1.5, color=OI["grey"], label="self-charging")
ax[2].plot(Bli, y, "x", ms=5, mew=1.2, color=OI["verm"], label="mass action (Le et al. 2022)")
LIC = {}
for k, p in P.items():
    LIC[k] = li_ratios(p, K0[k])
    ax[2].plot(LIC[k], y + 0.0, "d", ms=3.5, mfc="none", mec=OI["blue"], mew=0.8, label="native charge" if k == "E1" else None)
    c2 = sum(((np.log10(v) - np.log10(o)) / 0.08) ** 2 for v, o in zip(LIC[k], obs))
    note(f"Fig5 Li pH5.6 {k}: " + ", ".join(f"{v:.2f}" for v in LIC[k]) + f"  chi2 {c2:.1f}")
c2A_li = sum(((np.log10(v) - np.log10(o)) / 0.08) ** 2 for v, o in zip(Ali, obs))
c2B_li = sum(((np.log10(v) - np.log10(o)) / 0.08) ** 2 for v, o in zip(Bli, obs))
note(f"Fig5 Li observed: " + ", ".join(f"{o:.2f}" for o in obs) + f";  A {', '.join(f'{v:.2f}' for v in Ali)} chi2 {c2A_li:.1f}; B chi2 {c2B_li:.1f}")
ax[2].set_xscale("log"); ax[2].set_yticks(y); ax[2].set_yticklabels([n.replace("CaCl2", "CaCl$_2$") for n in names], fontsize=7)
ax[2].set_xlabel("ratio of $K_\\mathrm{i}$"); ax[2].axvline(1, color=OI["grey"], lw=0.5, ls=":")
ax[2].set_title("c  blind test (Li 2021)", loc="left", fontweight="bold", fontsize=8.5)
ax[2].set_ylim(-2.4, len(names) - 0.4)
ax[2].legend(loc="lower center", fontsize=5.8, handletextpad=0.3, ncol=2, columnspacing=0.6)
fig.savefig(os.path.join(FIG, "fig5_blind_tests.pdf")); plt.close(fig)
for k, p in P.items():
    kp = {pH: Kcm7(p, 1.0, 10.0, K0[k], pH=pH) for pH in (5, 6, 7, 8)}
    note(f"pH test {k}: " + " / ".join(f"{kp[pH]/kp[7]:.2f}" for pH in (5, 6, 8)) + "  (observed 1.18 / 1.10 / 0.93)")

# =================================================================== Fig 6: salt and pH sensitivity, analytic vs numerical
I = np.logspace(-4, -0.5, 36)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.05))
fig.subplots_adjust(left=0.08, right=0.98, top=0.92, bottom=0.30, wspace=0.28)
for pH, ls in ((7.0, "-"), (5.6, "--")):
    for k, p in P.items():
        lnK = np.array([-phi(p, pH, c) for c in I])
        ns_num = np.gradient(lnK, np.log(I))
        ax[0].plot(I * 1e3, ns_num, color=MCOL[k], lw=1.0, ls=ls, label=(MLAB[k] if pH == 7.0 else None))
        # analytic: n_s = t / (1 + 2 v t), t = tanh(phi/2), v = 1 - theta_OH
        ph0 = np.array([phi(p, pH, c) for c in I])
        xo = p["Koh"] * 10 ** -(14 - pH) * np.exp(-ph0); xh = p["Kh"] * 10 ** -pH * np.exp(ph0)
        v = (1 + xh) / (1 + xo + xh); t = np.tanh(ph0 / 2)
        ns_an = t / (1 + 2 * v * t)
        if k == "E4":
            ax[0].plot(I[::4] * 1e3, ns_an[::4], "o", ms=3, mfc="none", mec=MCOL[k], mew=0.7,
                       label=("E4, closed-form result" if pH == 7.0 else None))
            err = np.max(np.abs(ns_an[2:-2] - ns_num[2:-2]))
            note(f"Fig6 pH {pH} E4: max |n_s analytic - numeric| = {err:.3f};  n_s at 0.1/1/10/100 mM: " +
                 ", ".join(f"{np.interp(np.log(c), np.log(I), ns_num):.2f}" for c in (1e-4, 1e-3, 1e-2, 1e-1)) +
                 f";  vacancy v at 1/10/100 mM: " + ", ".join(f"{np.interp(np.log(c), np.log(I), v):.2f}" for c in (1e-3, 1e-2, 1e-1)) +
                 f";  phi at 1/10/100 mM: " + ", ".join(f"{np.interp(np.log(c), np.log(I), ph0):.2f}" for c in (1e-3, 1e-2, 1e-1)))
        # pH exponent n_pH = -d log10 K / d pH  (numerical, central difference)
        if pH == 7.0:
            npH = []
            for c in I:
                d = 0.05
                npH.append(-(-phi(p, pH + d, c) + phi(p, pH - d, c)) / (2 * d) / np.log(10))
            npH = np.array(npH)
            ax[1].plot(I * 1e3, npH, color=MCOL[k], lw=1.0)
            an = 2 * v * t / (1 + 2 * v * t)
            if k == "E4":
                ax[1].plot(I[::4] * 1e3, an[::4], "o", ms=3, mfc="none", mec=MCOL[k], mew=0.7)
                note(f"Fig6 n_pH E4 pH7 at 1/10/100 mM: " + ", ".join(f"{np.interp(np.log(c), np.log(I), npH):.3f}" for c in (1e-3, 1e-2, 1e-1))
                     + f"; max |analytic - numeric| {np.max(np.abs(an-npH)):.3f}")
Ib = np.logspace(-4, -0.5, 30)
nb = np.gradient(np.log([KB(1e-3, c * 1e3) for c in Ib]), np.log(Ib))
ax[0].plot(Ib * 1e3, nb, color=OI["verm"], lw=1.2, ls="-.", label="B (Le 2021)")
ax[0].axhline(1 / 3, color=OI["orange"], lw=0.7, ls=":")
ax[0].text(250, 0.345, "1/3", fontsize=6.5, color=OI["orange"], va="bottom", ha="right")
dat = [(np.sqrt(1.5 * 10), 0.46, "Li 2021 (pH 5.6)", "s"), (np.sqrt(10 * 30), 0.23, None, "s"),
       (np.sqrt(1 * 5), 0.66, "Lyu & Brusseau 2020 (pH 7)", "o"), (np.sqrt(5 * 10), 1.28, None, "o"), (np.sqrt(10 * 100), 0.18, None, "o")]
for x_, y_, lab, m in dat:
    ax[0].plot(x_, y_, m, ms=4.5, mfc="k" if m == "s" else "white", mec="k", label=lab)
ax[0].plot([0.08, 500], [0.267, 0.267], color=OI["purple"], lw=2.2, alpha=0.6, solid_capstyle="butt", label="Stults 2023, 0.08 to 500 mM average")
ax[0].set_xscale("log"); ax[0].set_xlabel("NaCl (mM)"); ax[0].set_ylabel(r"$n_s = \partial\ln K_\mathrm{i}/\partial\ln c_s$")
ax[0].set_ylim(0, 1.35); ax[0].set_xlim(0.08, 320)
ax[0].set_title("a  salt exponent (solid pH 7, dashed pH 5.6)", loc="left", fontweight="bold", fontsize=8.5)
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, fontsize=6.3, bbox_to_anchor=(0.5, 0.0), columnspacing=1.0)
ax[1].set_xscale("log"); ax[1].set_xlabel("NaCl (mM)"); ax[1].set_ylabel(r"$n_\mathrm{pH} = -\partial\log_{10}K_\mathrm{i}/\partial\mathrm{pH}$")
ax[1].axhline(0, color=OI["verm"], lw=1.2, ls="-.")
ax[1].text(0.15, 0.012, "A and B: no pH dependence", color=OI["verm"], fontsize=6.5)
ax[1].set_title("b  pH exponent at pH 7", loc="left", fontweight="bold", fontsize=8.5)
fig.savefig(os.path.join(FIG, "fig6_sensitivities.pdf")); plt.close(fig)

# =================================================================== Fig 7: registered predictions and design power
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.45), constrained_layout=True, gridspec_kw={"width_ratios": [1, 1, 1.15]})
ss = np.logspace(-4, -1, 40)
for a, pH, t in ((ax[0], 7.0, "a  pH 7"), (ax[1], 5.6, "b  pH 5.6")):
    curves = []
    for k, p in P.items():
        ref = phi(p, pH, 1e-3)
        curves.append([np.exp(-(phi(p, pH, c) - ref)) for c in ss])
    curves = np.array(curves)
    a.fill_between(ss * 1e3, curves.min(0), curves.max(0), color=OI["blue"], alpha=0.3, lw=0, label="native charge")
    fB = davies_f(ss + BG); bref = (davies_f(1e-3 + BG) * (1e-3 + BG)) ** ALPHA
    a.plot(ss * 1e3, (fB * (ss + BG)) ** ALPHA / bref, color=OI["verm"], lw=1.1, ls="--", label="B")
    a.axhline(1, color=OI["grey"], lw=1.1, label="A")
    for s in (1e-4, 1e-3, 1e-2, 1e-1):
        a.axvline(s * 1e3, color="k", lw=0.3, ls=":")
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("NaCl (mM)"); a.set_ylim(0.1, 25)
    a.set_title(t, loc="left", fontweight="bold", fontsize=8.5)
ax[0].set_ylabel(r"$K_\mathrm{i}/K_\mathrm{i}$(1 mM, same pH)"); ax[0].legend(loc="upper left", fontsize=6.5)
# power (results_power_pfoa_only.txt, 5 replicates, noise 0.15 log10)
truths = ["A", "A + salting-out", r"B, $\alpha$ 0.654", r"B, $\alpha$ 0.3", "C E1", "C E2", "C E3", "C E4", "C steep", "C weak"]
p7 = [0.994, 0.985, 0.889, 0.923, 0.992, 0.918, 0.456, 0.883, 0.069, 0.343]
p75 = [0.992, 0.978, 1.000, 0.998, 0.999, 1.000, 1.000, 1.000, 1.000, 0.543]
yy = np.arange(len(truths))[::-1]
ax[2].barh(yy + 0.18, p7, height=0.34, color=OI["grey"], label="pH 7 only (20 runs)")
ax[2].barh(yy - 0.18, p75, height=0.34, color=OI["blue"], label="pH 7 + 5.6 (40 runs)")
ax[2].set_yticks(yy); ax[2].set_yticklabels(truths, fontsize=6.8); ax[2].set_xlim(0, 1)
ax[2].axvline(0.95, color="k", lw=0.5, ls=":")
ax[2].set_xlabel("fraction correctly identified")
ax[2].set_title("c  design power, PFOA only", loc="left", fontweight="bold", fontsize=8.5)
ax[2].set_ylim(-2.0, len(truths) - 0.4)
ax[2].legend(loc="lower left", fontsize=6, ncol=1)
fig.savefig(os.path.join(FIG, "fig7_predictions.pdf")); plt.close(fig)

# =================================================================== Fig 8: regime map (E4, pH 7)
p = P["E4"]; k0 = K0["E4"]
Cg = np.logspace(-6, 2, 49)            # mg/L
Sg = np.logspace(-1, 2.5, 29)          # mM
RAT_ = np.zeros((len(Sg), len(Cg))); FR = np.zeros_like(RAT_)
RATA = np.zeros_like(RAT_)
for i, s in enumerate(Sg):
    ktr = Kcm7(p, 1e-7, s, k0)
    ktrA = Kcm7(PA, 1e-7, s, K0A)
    for j, c in enumerate(Cg):
        Cm = c / MW
        phid, phi0, g = solve(7.0, p, nacl_M=s / 1000, bg_M=BG, C=Cm, K0=k0)
        RAT_[i, j] = g / Cm * 100 / ktr
        FR[i, j] = F * g / max(native(phi0, 7.0, p), 1e-12)
        RATA[i, j] = Kcm7(PA, c, s, K0A) / ktrA
fig, ax = plt.subplots(figsize=(4.6, 3.1), constrained_layout=True)
cf = ax.contourf(Cg, Sg, np.log10(FR), levels=np.arange(-6, 3.01, 0.5), cmap="Blues_r", extend="both")
cb = fig.colorbar(cf, ax=ax, pad=0.02); cb.set_label(r"$\log_{10}(F\Gamma/\sigma_\mathrm{nat})$", fontsize=8)
cs1 = ax.contour(Cg, Sg, FR, levels=[1.0], colors="k", linewidths=1.2)
cs2 = ax.contour(Cg, Sg, RAT_, levels=[0.8], colors=OI["orange"], linewidths=1.2, linestyles="--")
cs3 = ax.contour(Cg, Sg, RATA, levels=[0.8], colors=OI["verm"], linewidths=0.9, linestyles=":")
ax.text(4.0, 1.0, r"$F\Gamma = \sigma_\mathrm{nat}$", fontsize=6.5, rotation=-78)
ax.text(0.09, 0.6, r"C: $K_\mathrm{i}$ 20% below trace", fontsize=6, color=OI["orange"], rotation=-82, ha="right")
ax.text(3e-6, 0.16, "native charge sets the potential", fontsize=7, color="white", fontweight="bold")
ax.text(4.5, 0.16, "adsorbed PFAS\nset it", fontsize=6.5, color="k", fontweight="bold")
for x0, x1, lab, yv in ((1e-5, 1e-3, "groundwater,\ndrinking water", 170), (1e-3, 1e-1, "wastewater,\nleachate", 170),
                        (1e-1, 50, "AFFF-impacted,\ntensiometry", 170)):
    ax.annotate("", xy=(x1, yv), xytext=(x0, yv), arrowprops=dict(arrowstyle="<->", lw=0.7, color="k"))
    ax.text(np.sqrt(x0 * x1), yv * 1.12, lab, ha="center", va="bottom", fontsize=5.8)
for (x_, y_, lab) in ((6.8e-3, 10, "Li 2021"), (1.0, 10, "Lyu 2020"), (1.0e-3, 10, "proposed")):
    ax.plot(x_, y_, "*" if lab == "proposed" else "o", ms=7 if lab == "proposed" else 4, mfc=OI["yellow"], mec="k", mew=0.6)
    ax.text(x_ * (0.7 if lab == "proposed" else 1.3), y_ * (1.15 if lab == "Lyu 2020" else 0.62), lab, fontsize=6, ha="right" if lab == "proposed" else "left")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.1, 320)
ax.set_xlabel("PFOA (mg L$^{-1}$)"); ax.set_ylabel("NaCl (mM)")
fig.savefig(os.path.join(FIG, "fig8_regimes.pdf")); plt.close(fig)
for s in (1, 10, 100):
    i = np.argmin(abs(Sg - s))
    j = np.argmax(FR[i] > 1)
    jj = np.argmax(RAT_[i] < 0.8)
    note(f"Fig8 NaCl {s} mM: F Gamma = sigma_nat at {Cg[j]:.3g} mg/L;  C self-suppression 20% at {Cg[jj]:.3g} mg/L")
    note(f"      sigma_nat(trace) = {native(phi(p,7.0,s/1000),7.0,p):.2e} C/m2,  predicted crossover sigma/(F K) = "
         f"{native(phi(p,7.0,s/1000),7.0,p)/(F*Kcm7(p,1e-7,s,k0)/100)*MW:.3g} mg/L")

# =================================================================== Fig 4: model-building profiles (results_profile_regulated.txt, results_stern_check.txt)
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.3), constrained_layout=True)
m = [1.0, 0.8, 0.6, 0.45, 0.33, 0.25]; c2m = [317.7, 334.0, 351.4, 351.3, 350.8, 350.8]
CSv = [10, 3.16, 1.0, 0.32, 0.10]; c2cs = [317.7, 317.8, 318.2, 320.7, 337.5]
CS2 = [1e3, 1.0, 0.5, 0.3, 0.2, 0.1]; lyu = [14.7, 15.1, 18.4, 24.6, 33.4, 58.5]; lic = [35.5, 45.5, 57.5, 75.3, 98.2, 159.7]
zsl = [1.00, 0.98, 0.96, 0.94, 0.90, 0.80]
ax[0].plot(m, np.array(c2m) - 317.7, "o-", color=OI["blue"], ms=3.5, lw=1)
ax[0].axhline(4, color="k", lw=0.5, ls=":"); ax[0].set_xlabel("site heterogeneity exponent $m$")
ax[0].set_ylabel(r"$\Delta\chi^2$ (bubble data)"); ax[0].invert_xaxis()
ax[0].set_title("a  heterogeneity", loc="left", fontweight="bold", fontsize=8.5)
ax[1].plot(CSv, np.array(c2cs) - 317.7, "o-", color=OI["green"], ms=3.5, lw=1)
ax[1].axhline(4, color="k", lw=0.5, ls=":"); ax[1].set_xscale("log"); ax[1].invert_xaxis()
ax[1].set_xlabel(r"Stern capacitance $C_S$ (F m$^{-2}$)"); ax[1].set_ylabel(r"$\Delta\chi^2$ (bubble data)")
ax[1].set_title("b  Stern layer", loc="left", fontweight="bold", fontsize=8.5)
xcs = [3.0, 1.0, 0.5, 0.3, 0.2, 0.1]
ax[2].plot(xcs, lic, "s-", color=OI["verm"], ms=3.5, lw=1, label=r"Li 2021 $\chi^2$")
ax[2].plot(xcs, lyu, "o-", color=OI["blue"], ms=3.5, lw=1, label="Lyu 2020 AICc")
ax2 = ax[2].twinx(); ax2.plot(xcs, zsl, "^--", color=OI["grey"], ms=3.5, lw=0.8); ax2.set_ylabel("zeta slope", color=OI["grey"])
ax2.spines["right"].set_visible(True); ax2.set_ylim(0.75, 1.02)
ax[2].set_xscale("log"); ax[2].invert_xaxis(); ax[2].set_xlabel(r"$C_S$ (F m$^{-2}$); leftmost: $C_S\to\infty$")
ax[2].set_ylabel("misfit to PFAS data"); ax[2].legend(loc="upper left", fontsize=6)
ax[2].set_title("c  PFAS tests vs Stern layer", loc="left", fontweight="bold", fontsize=8.5)
fig.savefig(os.path.join(FIG, "fig4_model_building.pdf")); plt.close(fig)

# =================================================================== numbers for text: Kelsall, predictions table
for k, p in P.items():
    s0 = native(0.0, 6.9, p)
    note(f"Kelsall {k}: sigma_nat(phi=0, pH 6.9) = {s0:.2e} C/m2 -> K0(DoTAB) = {s0/(F*1.5e-7*1000)*100:.4f} cm  ({s0/(F*1.5e-7*1000)/K0[k]:.1f} x PFOA K0)")
for k, p in P.items():
    r7 = [np.exp(-(phi(p, 7.0, c) - phi(p, 7.0, 1e-3))) for c in (1e-4, 1e-2, 1e-1)]
    r5 = [np.exp(-(phi(p, 5.6, c) - phi(p, 5.6, 1e-3))) for c in (1e-4, 1e-2, 1e-1)]
    prr = [np.exp(-(phi(p, 5.6, c) - phi(p, 7.0, c))) for c in (1e-3, 1e-2)]
    ca = [np.exp(-(phi(p, 7.0, cacl2=c / 3) - phi(p, 7.0, c))) for c in (1e-3, 1e-2)]
    cat = [np.exp(+(phi(p, 7.0, c) - phi(p, 7.0, 1e-3))) for c in (1e-4, 1e-2, 1e-1)]
    note(f"Pred {k}: pH7 {r7[0]:.2f}/{r7[1]:.2f}/{r7[2]:.2f}  pH5.6 {r5[0]:.2f}/{r5[1]:.2f}/{r5[2]:.2f}  pHratio {prr[0]:.2f}/{prr[1]:.2f}"
         f"  Ca/Na {ca[0]:.2f}/{ca[1]:.2f}  cation pH7 {cat[0]:.2f}/{cat[1]:.2f}/{cat[2]:.2f}  psi pH7 1/10/100 mM "
         + "/".join(f"{-KT*phi(p,7.0,c):.0f}" for c in (1e-3, 1e-2, 1e-1)))
open(os.path.join(HERE, "numbers_v03.txt"), "w", encoding="utf-8").write("\n".join(NUM))
print("done")
