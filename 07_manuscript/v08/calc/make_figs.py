"""
Figures and statistics for the model-testing guide (2026-11-24). Every curve comes from the project's model code:
  C-OH (registered)  02_analysis/model_calculator.py   (members E1-E4)
  C-imp              02_analysis/impurity_charge.py    (members as in power_two_C.py)
  Model 1b           02_analysis/beyond_mean_field.py solve2 with the image term S (z = 0 and 0.3 nm), refit as in model1b.py
Data: 05_findings/model_testing_data/*.md and the findings files (sources in each list below).
Model 1b calibration is cached in calc/fits_1b.json (delete it to refit).
Run: python make_figs.py -> ../figs/*.pdf and stats.txt
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
AN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "02_analysis"))
FIG = os.path.join(HERE, "..", "figures")
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


mc = {"__file__": os.path.join(AN, "model_calculator.py"), "__name__": "mc"}
exec(open(mc["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], mc)
im = {"__file__": os.path.join(AN, "impurity_charge.py"), "__name__": "im"}
exec(open(im["__file__"], encoding="utf-8").read().split('say(f"K_A')[0], im)
bm = {"__file__": os.path.join(AN, "beyond_mean_field.py"), "__name__": "bm"}
exec(open(bm["__file__"], encoding="utf-8").read().split('say(f"Bjerrum length')[0], bm)
MW, KT = 414.07, 25.69
MEM = mc["MEMBERS"]
IMP = {"E1": (39, 5.66, 0.5), "E2": (87, 6.05, 0.2), "E3": (67, 6.69, 0.3), "E4": (48, 6.01, 0.8)}

# ---------------------------------------------------------------- model 1b fits (cached)
CACHE = os.path.join(HERE, "fits_1b.json")
VARS = {"MF": {}, "S0": {"S": 1, "z": 0.0}, "S3": {"S": 1, "z": 0.3}}
if os.path.exists(CACHE):
    FITS = json.load(open(CACHE))
else:
    FITS = {}
    for vn, v in VARS.items():
        for mn, sets in bm["MEMBERS"].items():
            x, cost, vv = bm["calibrate"](sets, v)
            p, bgC = bm["unpack"](x)
            b = bm["blind"](p, vv)
            FITS[f"{vn}|{mn}"] = {"p": {k: float(val) for k, val in p.items()}, "v": vv, "K0": float(b["K0"])}
            print("fitted", vn, mn, flush=True)
    json.dump(FITS, open(CACHE, "w"), indent=1)


def fits(vn):
    return [(f["p"], f["v"], f["K0"]) for k, f in FITS.items() if k.startswith(vn + "|")]


# ---------------------------------------------------------------- model wrappers
def psi_oh(salt, pH, ca=0.0):     # mV, list over members
    return [mc["predict"](v, salt, pH, ca, 1)["psi_mV"] for v in MEM.values()]


def phi_imp(v, salt, pH, ca=0.0):
    q = {"cA": v[0] * 1e-6, "pKa": v[1], "cB": v[2] * 1e-6}
    return im["solve_i"](pH, q, nacl_M=salt * 1e-3, cacl2_M=ca * 1e-3, bg_M=2.5e-6)[0]


def psi_imp(salt, pH, ca=0.0):
    return [-phi_imp(v, salt, pH, ca) * KT for v in IMP.values()]


def psi_1b(salt, pH, vn="S0"):
    return [bm["zeta2"](pH, p, v, nacl_M=salt / 1000) for p, v, _ in fits(vn)]


def K_oh(salt, pH, ca=0.0):       # cm, trace 1 ug/L
    return [mc["predict"](v, salt, pH, ca, 1)["K_cm"] for v in MEM.values()]


def K_1b(salt, pH, vn="S0", ca_M=0.0):
    return [bm["K2"](p, v, 1e-3, salt, K0, pH=pH, ca_M=ca_M) for p, v, K0 in fits(vn)]


C_OH, C_IMP, C_1B, C_DAT = "#0F766E", "#B45309", "#6D28D9", "#1F2A37"
from matplotlib.ticker import FuncFormatter, NullFormatter, LogLocator


def plain(ax, axes="xy", xsubs=(1.0, 2.0, 5.0)):
    for a in ((ax.xaxis,) if "x" in axes else ()) + ((ax.yaxis,) if "y" in axes else ()):
        a.set_major_locator(LogLocator(base=10, subs=xsubs if a is ax.xaxis else (1.0, 2.0, 5.0))); a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}")); a.set_minor_formatter(NullFormatter())


plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})

# ---------------------------------------------------------------- F1 bubble zeta vs pH
ZETA = {"Elmahdy 2008, 1 mM KCl": (1.0, [(3.1, 1.4, 5), (5.3, -19, 5), (7.7, -27, 5), (9.9, -34, 5)]),
        "Jia 2013, 1 mM KCl": (1.0, [(3.5, 1.6, 2), (6.5, -5.8, 2), (10.5, -21.2, 2)]),
        "Oliveira 2011, 10 mM NaCl": (10.0, [(2, 0, 3), (4, -40, 3), (6, -47, 3), (8, -65, 3), (10, -59, 3)]),
        "Li 1991, 10 mM NaCl": (10.0, [(3, -25, 10), (5, -40, 10), (7, -55, 10), (9, -70, 10)]),
        "Li 1991, 100 mM NaCl": (100.0, [(3, -15, 10), (5, -28, 10), (7, -40, 10), (9, -50, 10)]),
        "Li 1991, 0.01 mM NaCl": (0.01, [(3, -35, 10), (5, -55, 10), (7, -75, 10), (9, -88, 10)])}
phs = np.linspace(2, 10.5, 40)
fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.6), sharex=True)
for ax, (name, (c, pts)) in zip(axs.flat, ZETA.items()):
    a = np.array([psi_oh(c, p) for p in phs]); b = np.array([psi_imp(c, p) for p in phs])
    ax.fill_between(phs, a.min(1), a.max(1), color=C_OH, alpha=0.25, lw=0, label="hydroxide closure")
    ax.fill_between(phs, b.min(1), b.max(1), color=C_IMP, alpha=0.25, lw=0, label="impurity closure")
    d = np.array(pts)
    ax.errorbar(d[:, 0], d[:, 1], yerr=d[:, 2], fmt="o", ms=3.5, color=C_DAT, capsize=2, label="data")
    ax.axhline(0, color="#9CA3AF", lw=0.5); ax.set_title(name, fontsize=8.5); ax.set_xlim(2, 10.6)
for ax in axs[1]: ax.set_xlabel("pH")
for ax in axs[:, 0]: ax.set_ylabel(r"$\zeta$ or $\psi$ (mV)")
axs[0, 0].legend(fontsize=7, loc="lower left")
fig.tight_layout(); fig.savefig(os.path.join(FIG, "f1_zeta_pH.pdf")); plt.close(fig)

# ---------------------------------------------------------------- F2 Li 1991 screening at pH 7
cs = np.logspace(-2, 2, 30)
fig, ax = plt.subplots(figsize=(3.6, 2.8))
for f, col, lab in ((psi_oh, C_OH, "hydroxide closure"), (psi_imp, C_IMP, "impurity closure"), (psi_1b, C_1B, "hydroxide + image, z = 0")):
    a = np.array([f(c, 7.0) for c in cs])
    ax.fill_between(cs, a.min(1), a.max(1), color=col, alpha=0.25, lw=0, label=lab)
ax.errorbar([0.01, 10, 100], [-75, -55, -40], yerr=10, fmt="o", color=C_DAT, capsize=2, label="Li 1991, pH 7")
ax.set_xscale("log"); ax.set_xlabel("NaCl (mM)"); ax.set_ylabel(r"$\zeta$ or $\psi$ (mV)"); ax.legend(fontsize=7); plain(ax, "x", xsubs=(1.0,))
fig.tight_layout(); fig.savefig(os.path.join(FIG, "f2_li_screening.pdf")); plt.close(fig)

# ---------------------------------------------------------------- F3 Buckley SDS series: one effective charge
EPS, kB, T, NAv = 77.9 * 8.854e-12, 1.380649e-23, 296.15, 6.02214e23
gc = lambda c: np.sqrt(8 * EPS * kB * T * c * 1e3 * NAv)          # c in mol/L
K0s = {"E1": 58e-6, "E2": 70e-6, "E3": 71e-6, "E4": 63e-6}
BK = {0.5e-3: 2.3e-6, 10e-3: 18.7e-6, 100e-3: 72.6e-6}
cc = np.logspace(np.log10(3e-4), np.log10(0.2), 50)
fig, ax = plt.subplots(figsize=(3.6, 2.8))
sig_all = []
for m, k0 in K0s.items():
    s0 = np.mean([gc(c + 0.075e-3) * np.sinh(np.log(k0 / BK[c]) / 2) for c in (0.5e-3, 10e-3)])
    sig_all.append(s0)
    ax.plot(cc * 1e3, k0 * np.exp(-2 * np.arcsinh(s0 / gc(cc + 0.075e-3))) * 1e6, color=C_OH, lw=1, alpha=0.8,
            label="one fixed charge (2 low-salt points)" if m == "E1" else None)
ax.axhspan(58, 71, color="#9CA3AF", alpha=0.3, lw=0, label=r"$K_0$, ceiling for a negative surface")
ax.plot([0.5, 10, 100], [2.3, 18.7, 72.6], "o", color=C_DAT, label="measured, PFOA (Buckley et al.)")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("NaCl (mM)"); ax.set_ylabel(r"$k'$ ($\mu$m)"); ax.legend(fontsize=6.5, loc="lower right"); plain(ax, xsubs=(1.0,))
fig.tight_layout(); fig.savefig(os.path.join(FIG, "f3_buckley.pdf")); plt.close(fig)
say(f"F3 Buckley: effective charge {min(sig_all):.2e}-{max(sig_all):.2e} C/m2 = {min(sig_all)/1.602e-19*1e-18:.3f}-{max(sig_all)/1.602e-19*1e-18:.3f} e/nm2")

# ---------------------------------------------------------------- F4 salt response: registered vs 1b
ss = np.logspace(-1, 2, 25)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8))
for pH, ax in ((7.0, axs[0]), (5.6, axs[1])):
    for f, col, lab in ((lambda s: K_oh(s, pH), C_OH, "native charge, mean field"), (lambda s: K_1b(s, pH, "S3"), C_1B, "with image correction, z = 0.3 nm")):
        ref = np.array(f(1.0)); a = np.array([np.array(f(s)) / ref for s in ss])
        ax.fill_between(ss, a.min(1), a.max(1), color=col, alpha=0.3, lw=0, label=lab)
    reg = {7.0: [(10, 2.4, 3.2), (100, 3.7, 5.2)], 5.6: [(10, 1.3, 2.1), (100, 1.5, 2.8)]}[pH]
    for s, lo, hi in reg:
        ax.plot([s, s], [lo, hi], color="k", lw=2.5, solid_capstyle="butt", label="stated prediction range" if s == 10 else None)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(f"pH {pH}"); ax.set_xlabel("NaCl (mM)"); plain(ax)
axs[0].set_ylabel(r"$K_i(I)/K_i(1\,\mathrm{mM})$"); axs[0].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "f4_salt_response.pdf")); plt.close(fig)

# ---------------------------------------------------------------- F5 Brusseau & Van Glubt pipeline
def szk(c, g0, b, a):
    return g0 - b * np.log1p(c / a)


def bvK(p, v, K0, na_M, ca_M, pH, cg):
    lc = np.log(cg / MW)
    G = np.array([bm["solve2"](pH, p, v, nacl_M=na_M, cacl2_M=ca_M, bg_M=2.5e-6, C=np.exp(l), K0=K0)[1] for l in lc])
    gam = -bm["R"] * bm["T"] * np.concatenate(([0.0], np.cumsum(0.5 * (G[1:] + G[:-1]) * np.diff(lc)))) * 1e3
    (g0, bb, a), _ = curve_fit(szk, np.exp(lc), gam, p0=(0.0, max(-gam[-1], 1e-3) / 3, np.exp(lc[len(lc) // 2])),
                               bounds=([-5, 1e-6, 1e-6], [5, 100, 1e4]), maxfev=20000)
    return bb / (bm["R"] * bm["T"] * 1e3) / (a + 0.1 / MW) * 1e6


BV = {"DI": (0.0, 0.0, 2.3), "0.01 M NaCl": (0.01, 0.0, 17), "0.1 M NaCl": (0.1, 0.0, 87), "0.01 M CaCl$_2$": (0.0, 0.01, 170)}
BVK = {}
for vn in ("MF", "S3"):
    vals = {k: [] for k in BV}
    for cg in (np.logspace(np.log10(0.5), 3, 22), np.logspace(-1, np.log10(300), 22)):
        for pH in (5.6, 7.0):
            for p, v, K0 in fits(vn):
                for k, (na, ca, _) in BV.items():
                    vals[k].append(bvK(p, v, K0, na, ca, pH, cg))
    BVK[vn] = vals
labels = ["0.1 M / 0.01 M NaCl", "CaCl$_2$ / NaCl", "DI / NaCl"]
keys = [("0.1 M NaCl", "0.01 M NaCl"), ("0.01 M CaCl$_2$", "0.01 M NaCl"), ("DI", "0.01 M NaCl")]
fig, ax = plt.subplots(figsize=(4.6, 2.8))
x = np.arange(3)
dat = [BV[a][2] / BV[b][2] for a, b in keys]
ax.bar(x - 0.27, dat, 0.25, color=C_DAT, label="measured (Brusseau & Van Glubt)")
for off, vn, col, lab in ((0.0, "MF", C_OH, "model, mean field"), (0.27, "S3", C_1B, "model with image correction")):
    r = [np.array(BVK[vn][a]) / np.array(BVK[vn][b]) for a, b in keys]
    lo = [q.min() for q in r]; hi = [q.max() for q in r]
    ax.bar(x + off, np.sqrt(np.array(lo) * np.array(hi)), 0.25, color=col, alpha=0.8, label=lab,
           yerr=[np.sqrt(np.array(lo) * np.array(hi)) - lo, np.array(hi) - np.sqrt(np.array(lo) * np.array(hi))], capsize=2)
    say(f"F5 {vn}: " + ", ".join(f"{l} {a:.3f}-{b:.3f}" for l, a, b in zip(labels, lo, hi)))
ax.set_yscale("log"); ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8); ax.set_ylabel("ratio of $K$"); ax.legend(fontsize=7); plain(ax, "y")
ax.axhline(1, color="#9CA3AF", lw=0.5)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "f5_bv2019.pdf")); plt.close(fig)

# ---------------------------------------------------------------- F6 Vo leachate vs Buckley, Triton
sp = ["PFHxS", "PFOA", "6:2 FTS", "PFOS", "PFBS"]
rat = [148 / 24.6, 162 / 27.0, 151 / 24.7, 158 / 44.4, 3.16 / 4.3]
fig, ax = plt.subplots(figsize=(3.6, 2.6))
ax.axhspan(2.3, 11.8, color=C_OH, alpha=0.2, lw=0, label="model range")
ax.bar(range(5), rat, color=C_DAT, width=0.6)
ax.set_xticks(range(5)); ax.set_xticklabels(sp, fontsize=8); ax.set_ylabel("$K$ leachate / $K$ 0.5 mM"); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "f6_vo.pdf")); plt.close(fig)

# ---------------------------------------------------------------- F7 parity: zeta and K
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2))
ax = axs[0]
for f, col, lab, mk in ((psi_oh, C_OH, "hydroxide closure", "o"), (psi_imp, C_IMP, "impurity closure", "s")):
    P, M, E = [], [], []
    for name, (c, pts) in ZETA.items():
        for pH, z, e in pts:
            if pH > 10:
                continue
            ps = f(c, pH); P.append(np.mean(ps)); M.append(z)
    P, M = np.array(P), np.array(M)
    r = np.corrcoef(P, M)[0, 1]; rmse = np.sqrt(np.mean((P - M) ** 2))
    ax.plot(M, P, mk, color=col, ms=3.5, alpha=0.85, label=f"{lab}: r = {r:.2f}, RMSE {rmse:.0f} mV")
    say(f"F7a zeta parity {lab}: n {len(P)}, Pearson r {r:.3f}, RMSE {rmse:.1f} mV, mean bias {np.mean(P-M):+.1f} mV")
ax.plot([-130, 10], [-130, 10], color="#9CA3AF", lw=0.8); ax.set_xlabel(r"measured $\zeta$ (mV)"); ax.set_ylabel(r"model $\psi$ (mV)")
ax.set_title("bubble potential, 4 labs not in the fit", fontsize=8.5); ax.set_ylim(top=48); ax.legend(fontsize=6.5, loc="upper left")

# K parity: clean-surface predictions where the model claims to apply (pH unknown -> 5.6 and 7 bracket)
KPTS = [("Ji 2021 column, 10 mM", 36, lambda f: f(10.0)), ("Ji 2021 ST, 10 mM", 32, lambda f: f(10.0)),
        ("Buckley Triton, 0.5 mM", 27, lambda f: f(0.5)), ("Vo leachate, Triton", 162, None)]
ax = axs[1]
for vn, col, lab, mk in (("OH", C_OH, "model, mean field", "o"), ("S3", C_1B, "with image correction", "D")):
    P, M, L, H = [], [], [], []
    for name, meas, fn in KPTS:
        if fn is None:
            na, ca = 1215.6 / 22.99 + 577.2 / 39.10, 86.5 / 40.08 + 55.0 / 24.31
            vals = (K_oh(na, 7.8, ca) if vn == "OH" else K_1b(na, 7.8, vn, ca_M=ca / 1000))
        else:
            vals = sum((fn(lambda s, pH=pH: K_oh(s, pH) if vn == "OH" else K_1b(s, pH, vn)) for pH in (5.6, 7.0)), [])
        v = np.array(vals) * 1e4
        P.append(np.sqrt(v.min() * v.max())); L.append(v.min()); H.append(v.max()); M.append(meas)
    for name, (a, b, c) in zip(BV, [(BV[k][2], BVK["MF" if vn == "OH" else "S3"][k], k) for k in BV]):
        v = np.array(b); P.append(np.sqrt(v.min() * v.max())); L.append(v.min()); H.append(v.max()); M.append(a)
    P, M, L, H = map(np.array, (P, M, L, H))
    lr = np.corrcoef(np.log10(P), np.log10(M))[0, 1]; rm = np.sqrt(np.mean((np.log10(P) - np.log10(M)) ** 2))
    ax.errorbar(M, P, yerr=[P - L, H - P], fmt=mk, color=col, ms=3.5, capsize=2, alpha=0.85,
                label=f"{lab}: r(log) = {lr:.2f}, typical factor {10**rm:.1f}")
    say(f"F7b K parity {lab}: n {len(P)}, Pearson r (log) {lr:.3f}, RMS log error {rm:.3f} (factor {10**rm:.2f}); "
        + "; ".join(f"{m:g}->{p:.1f}" for m, p in zip(M, P)))
ax.plot([1, 400], [1, 400], color="#9CA3AF", lw=0.8)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel(r"measured $K$ ($\mu$m)"); ax.set_ylabel(r"model $K$ ($\mu$m)")
ax.set_title("PFOA $K$, data not in the fit", fontsize=8.5); plain(ax); ax.legend(fontsize=6.5, loc="upper left")
fig.tight_layout(); fig.savefig(os.path.join(FIG, "f7_parity.pdf")); plt.close(fig)

# ---------------------------------------------------------------- numbers for the text
for pH in (7.0, 5.6):
    for vn in ("OH", "S0", "S3"):
        f = (lambda s: K_oh(s, pH)) if vn == "OH" else (lambda s, vn=vn: K_1b(s, pH, vn))
        k1 = np.array(f(1.0)); r10 = np.array(f(10.0)) / k1; r100 = np.array(f(100.0)) / k1
        say(f"ratios pH {pH} {vn}: 10/1 {r10.min():.2f}-{r10.max():.2f}, 100/1 {r100.min():.2f}-{r100.max():.2f}")
ex = mc["predict"](MEM["E4 all labs"], 10, 7.0, 0, 1)
say(f"worked example E4 10 mM pH 7: psi {ex['psi_mV']:.1f} mV, K {ex['K_cm']:.4f} cm; 1 mM K {mc['predict'](MEM['E4 all labs'], 1, 7.0, 0, 1)['K_cm']:.5f} cm")
open(os.path.join(HERE, "stats.txt"), "w", encoding="utf-8").write("\n".join(OUT))
