"""v1.0 ES&T figures that use the minimal model (17 Dec 2026):
  fig_headline.pdf  a: nine unseen trace ratios, measured vs predicted (A, B, C minimal); b: high-coverage tension check
  fig_parity_min.pdf  a: bubble zeta parity (calibration only, unchanged); b: PFOA K parity, minimal model
  toc_graphic.pdf/.tif  TOC graphic, 3.25 x 1.75 in
Numbers come from 02_analysis/checks/fix_combinations (combos.py, combos_results.json) and
02_analysis/checks/trace_paper/trace_numbers.py.  Nothing is fitted here."""
import os, sys, json, runpy
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter, LogLocator
from scipy.optimize import curve_fit
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
FC = os.path.join(ROOT, "02_analysis", "checks", "fix_combinations")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
sys.path.insert(0, FC)
from coh_q import Mq as M
C = runpy.run_path(os.path.join(FC, "combos.py"), run_name="lib")
RES = json.load(open(os.path.join(FC, "combos_results.json")))
state, curve, MEM, MW, R, T = M["state"], M["curve"], M["MEMBERS"], M["g"]["MW"], M["R"], M["T"]
KW = dict(Gm=2.47e-6, a_na=1.9, a_ca=None, Kh=15.0, prot="intrinsic")
ROWS = [r for r in RES if r["picture"] == "C-OH" and r["attraction"] == "v06" and float(r["Kh"]) == 15.0]
K0 = {r["member"]: r["K0_cm"] for r in ROWS}
V = lambda mn: (*MEM[mn][:4], K0[mn])
def Ktr(mn, cmg, na_mM, pH, ca_M=0.0):
    c = cmg / MW
    return state(V(mn), na_mM / 1000, ca_M, c, "Na", pH, **KW)["G"] / c * 100
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "font.family": "DejaVu Sans",
                     "pdf.fonttype": 42, "savefig.dpi": 300})
C_MIN, C_A, C_B, C_DAT, C_NA, C_CA, C_H = "#0F766E", "#6B7280", "#B45309", "#1F2A37", "#2563EB", "#D97706", "#7C3AED"
def plain(ax, axes="xy"):
    for a in ((ax.xaxis,) if "x" in axes else ()) + ((ax.yaxis,) if "y" in axes else ()):
        a.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0))); a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}")); a.set_minor_formatter(NullFormatter())
tag = lambda a, s: a.text(-0.18, 1.04, s, transform=a.transAxes, fontsize=10, fontweight="bold")

# ------------------------------------------------------------------ headline
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.3))
a = ax[0]
names = ["pH 5/7", "pH 6/7", "pH 8/7"] + [n for n, _, _ in C["RAT"]]
meas = np.array(C["PH_MEAS"] + C["LI_MEAS"])
pred = np.array([r["ph"] + r["li"] for r in ROWS])           # members x 9
lo, hi = pred.min(0), pred.max(0); gm = np.sqrt(lo * hi)
# B: Li ratios from the published mixed-salt constants (trace limit), no pH response
KB = {}
for salt, I in C["LI"]:
    na, ca = (I / 1000, 0.0) if salt == "NaCl" else (0.0, I / 3000)
    KB[(salt, I)] = C["b_trace"](na, ca, True)
bpred = np.array([1, 1, 1] + [KB[x] / KB[y] for _, x, y in C["RAT"]])
xx = np.logspace(np.log10(0.6), np.log10(20), 10)
a.fill_between(xx, xx / 2, xx * 2, color="#E5E7EB", lw=0, label="within a factor of 2")
a.plot(xx, xx, color="#9CA3AF", lw=0.8)
a.plot(meas, np.ones_like(meas), "s", color=C_A, ms=4, mfc="white", label="A, self-charging")
a.plot(meas, bpred, "x", color=C_B, ms=5, mew=1.2, label="B, mass action (Le 2022 constants)")
a.errorbar(meas, gm, yerr=[gm - lo, hi - gm], fmt="D", color=C_MIN, ms=4.5, capsize=2, label="C, native charge (this work)")
rms = lambda p: 10 ** np.sqrt(np.mean((np.log10(p) - np.log10(meas)) ** 2))
nine = [r["nine_rms_log"] for r in ROWS]
a.text(0.97, 0.04, f"typical miss: A {rms(np.ones_like(meas)):.1f}×, B {rms(bpred):.1f}×,\nC {10**min(nine):.1f}–{10**max(nine):.1f}×",
       transform=a.transAxes, ha="right", va="bottom", fontsize=7)
a.set(xscale="log", yscale="log", xlim=(0.6, 20), ylim=(0.6, 20), xlabel="measured ratio of $K_\\mathrm{i}$", ylabel="predicted ratio of $K_\\mathrm{i}$")
plain(a); a.legend(loc="upper left", fontsize=6.8); a.set_title("Trace PFOA: nine ratios never used in fitting", loc="left", fontsize=8.5)
tag(a, "a")
a = ax[1]
def shift(lab):
    t = [r["tension"][lab] for r in ROWS]
    s = [x["model"] - x["meas"] for x in t if x["model"] is not None]
    return 10 ** min(s), 10 ** max(s)
SETS = [("Na", C_NA, "o", [("Le A: Na-PFOA, NaCl %d mM, CaCl2 0 mM" % n, n) for n in (0, 50, 100, 200, 300, 500)] + [("Alraigi: PFOA acid, 0.06 M NaCl", 60)]),
        ("Ca", C_CA, "D", [("Le C: Ca-PFOA, NaCl 0 mM, CaCl2 %s mM" % n, float(n) * 3) for n in ("0", "1", "10", "150")]
                          + [("Le E: Na-PFOA, NaCl 1 mM, CaCl2 0.5 mM", 2.5), ("Le E: Na-PFOA, NaCl 10 mM, CaCl2 5 mM", 25), ("Le E: Na-PFOA, NaCl 100 mM, CaCl2 50 mM", 250),
                             ("Alraigi: PFOA acid, 0.06 M CaCl2", 180)]),
        ("acid", C_H, "s", [("Alraigi: PFOA acid, DI", 0)])]
a.axhspan(0.5, 2, color="#E5E7EB", lw=0)
a.axhline(1, color="#9CA3AF", lw=0.8)
for nm, col, mk, items in SETS:
    for k, (lab, I) in enumerate(items):
        l, h = shift(lab); g = np.sqrt(l * h); x = max(I, 0.3) * (1.12 if nm == "Ca" else 1.0)
        a.errorbar(x, g, yerr=[[g - l], [h - g]], fmt=mk, color=col, ms=4.5, capsize=2,
                   label={"Na": "Na$^+$ counter-ion and NaCl", "Ca": "Ca$^{2+}$ present", "acid": "free acid, no salt"}[nm] if k == 0 else None)
a.set(xscale="log", yscale="log", xlim=(0.2, 800), ylim=(0.5, 20), xlabel="ionic strength of added salt (mM; 0 plotted at 0.3)",
      ylabel="model under-adsorption factor\n(concentration for 10 mN m$^{-1}$, model/measured)")
plain(a); a.legend(loc="upper left", fontsize=6.8)
a.set_title("Above 1 mg L$^{-1}$: Ca$^{2+}$ described, Na$^+$ not", loc="left", fontsize=8.5)
tag(a, "b")
fig.tight_layout(w_pad=2.0)
fig.savefig(os.path.join(OUT, "fig_headline.pdf")); fig.savefig(os.path.join(OUT, "fig_headline.png"), dpi=200); plt.close(fig)
print("headline: A", rms(np.ones_like(meas)), "B", rms(bpred), "C", [10 ** x for x in nine], "B ratios", np.round(bpred, 2))

# ------------------------------------------------------------------ parity
mc = {"__file__": os.path.join(ROOT, "02_analysis", "model_calculator.py"), "__name__": "mc"}
exec(open(mc["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], mc)
ZETA = {"Elmahdy 2008, 1 mM KCl": (1.0, [(3.1, 1.4), (5.3, -19), (7.7, -27), (9.9, -34)]),
        "Jia 2013, 1 mM KCl": (1.0, [(3.5, 1.6), (6.5, -5.8), (10.5, -21.2)]),
        "Oliveira 2011, 10 mM NaCl": (10.0, [(2, 0), (4, -40), (6, -47), (8, -65), (10, -59)]),
        "Li 1991, 10 mM NaCl": (10.0, [(3, -25), (5, -40), (7, -55), (9, -70)]),
        "Li 1991, 100 mM NaCl": (100.0, [(3, -15), (5, -28), (7, -40), (9, -50)]),
        "Li 1991, 0.01 mM NaCl": (0.01, [(3, -35), (5, -55), (7, -75), (9, -88)])}
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.2))
a = ax[0]; P, Mz = [], []
for name, (c, pts) in ZETA.items():
    for pH, z in pts:
        if pH > 10: continue
        P.append(np.mean([mc["predict"](v, c, pH, 0, 1)["psi_mV"] for v in mc["MEMBERS"].values()])); Mz.append(z)
P, Mz = np.array(P), np.array(Mz); r = np.corrcoef(P, Mz)[0, 1]; rmse = np.sqrt(np.mean((P - Mz) ** 2))
a.plot(Mz, P, "o", color=C_MIN, ms=4); a.plot([-100, 10], [-100, 10], color="#9CA3AF", lw=0.8)
a.text(0.04, 0.96, f"n = {len(P)}, r = {r:.2f}, RMSE {rmse:.0f} mV", transform=a.transAxes, va="top", fontsize=7)
a.set(xlabel="measured bubble $\\zeta$ (mV)", ylabel="model native $\\psi$ (mV)"); a.set_title("Bubble potential, four laboratories not in the fit", loc="left", fontsize=8.5)
tag(a, "a")
print(f"zeta parity n {len(P)} r {r:.3f} rmse {rmse:.1f} bias {np.mean(P-Mz):+.1f}")
a = ax[1]
def szk(c, g0, b, aa): return g0 - b * np.log1p(c / aa)
def bv(mn, na_M, ca_M, pH, cg):
    Pi = curve(V(mn), na_M, ca_M, "Na", pH, cg / MW / 1000, KW)
    (g0, b, aa), _ = curve_fit(szk, cg / MW, -Pi, p0=(0.0, max(Pi[-1], 1e-3) / 3, cg[len(cg) // 2] / MW), bounds=([-5, 1e-6, 1e-6], [5, 100, 1e4]), maxfev=20000)
    return b / (R * T * 1e3) / (aa + 0.1 / MW) * 1e6
PTS = []
for lab, (na, ca, meas) in {"BVG, water": (0.0, 0.0, 2.3), "BVG, 0.01 M NaCl": (0.01, 0.0, 17), "BVG, 0.1 M NaCl": (0.1, 0.0, 87), "BVG, 0.01 M CaCl$_2$": (0.0, 0.01, 170)}.items():
    vals = [bv(mn, na, ca, pH, cg) for cg in (np.logspace(np.log10(0.5), 3, 22), np.logspace(-1, np.log10(300), 22)) for pH in (5.6, 7.0) for mn in MEM]
    PTS.append((lab, meas, min(vals), max(vals), "o"))
for lab, meas, na in (("Ji, column", 36, 10), ("Ji, tension", 32, 10), ("Buckley, Triton", 27, 0.5)):
    vals = [Ktr(mn, 1e-3, na, pH) * 1e4 for mn in MEM for pH in (5.6, 7.0)]
    PTS.append((lab, meas, min(vals), max(vals), "s"))
na_vo, ca_vo = 1215.6 / 22.99 + 577.2 / 39.10, 86.5 / 40.08 + 55.0 / 24.31
vals = [Ktr(mn, 1e-3, na_vo, 7.8, ca_vo / 1000) * 1e4 for mn in MEM]; PTS.append(("Vo, leachate", 162, min(vals), max(vals), "^"))
for lab, meas, l, h, mk in PTS:
    g = np.sqrt(l * h); a.errorbar(meas, g, yerr=[[g - l], [h - g]], fmt=mk, ms=4.5, capsize=2, label=lab)
    print(f"K parity {lab}: measured {meas}, model {l:.1f}-{h:.1f}, gm {g:.1f}, measured/model {meas/g:.2f}")
Pm = np.array([np.sqrt(l * h) for _, _, l, h, _ in PTS]); Mm = np.array([m for _, m, _, _, _ in PTS])
lr = np.corrcoef(np.log10(Pm), np.log10(Mm))[0, 1]; rm = np.sqrt(np.mean((np.log10(Pm) - np.log10(Mm)) ** 2))
print(f"K parity n {len(Pm)} r(log) {lr:.3f} factor {10**rm:.2f}")
a.axhspan(K0and := min(K0.values()) * 1e4, max(K0.values()) * 1e4, color="#E5E7EB", lw=0)
a.text(380, 5.5, "grey band: $K_0$, the ceiling\nfor a negative surface", fontsize=6.5, color="#4B5563", ha="right", va="center")
a.plot([1, 400], [1, 400], color="#9CA3AF", lw=0.8)
a.set(xscale="log", yscale="log", xlim=(1, 400), ylim=(0.7, 400), xlabel="measured $K$ (µm)", ylabel="model $K$ (µm)")
a.text(0.97, 0.04, f"r(log) = {lr:.2f}, typical factor {10**rm:.1f}", transform=a.transAxes, ha="right", fontsize=7)
plain(a); a.legend(loc="upper left", fontsize=6.2, ncol=1); a.set_title("PFOA $K$, data not in the fit", loc="left", fontsize=8.5)
tag(a, "b")
fig.tight_layout(w_pad=2.0)
fig.savefig(os.path.join(OUT, "fig_parity_min.pdf")); fig.savefig(os.path.join(OUT, "fig_parity_min.png"), dpi=200); plt.close(fig)

# ------------------------------------------------------------------ TOC graphic (3.25 x 1.75 in, sans-serif 6-8 pt)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
fig = plt.figure(figsize=(3.25, 1.75))
s = fig.add_axes([0.0, 0.0, 0.5, 1.0]); s.set_xlim(0, 1); s.set_ylim(0, 1); s.axis("off")
th = np.linspace(np.pi * 0.08, np.pi * 0.92, 200)
s.fill_between(0.5 + 0.62 * np.cos(th), 0.12 + 0.62 * np.sin(th), 1.0, color="#E0F2FE", lw=0)
s.plot(0.5 + 0.62 * np.cos(th), 0.12 + 0.62 * np.sin(th), color="#0369A1", lw=1.2)
s.text(0.06, 0.9, "air (bubble)", ha="left", fontsize=7, color="#0369A1")
for t in (0.2, 0.3, 0.4, 0.6, 0.7, 0.8):
    t *= np.pi
    s.text(0.5 + 0.565 * np.cos(t), 0.12 + 0.565 * np.sin(t), "−", ha="center", va="center", fontsize=8, color="#DC2626", fontweight="bold")
for x, y in ((0.14, 0.43), (0.86, 0.43), (0.3, 0.5), (0.7, 0.5)):
    s.text(x, y, "+", ha="center", va="center", fontsize=7, color="#2563EB")
hx, hy = 0.5, 0.12 + 0.62
s.plot([hx, hx], [hy + 0.03, hy + 0.2], color="#374151", lw=2.2, solid_capstyle="round")
s.plot(hx, hy, "o", color="#DC2626", ms=4.5, zorder=3); s.text(hx + 0.05, hy + 0.1, "PFOA", fontsize=6.5, color="#374151")
s.text(0.5, 0.2, "water", ha="center", fontsize=7, color="#0369A1")
s.text(0.5, 0.03, "native charge sets $K_\\mathrm{i}$ at trace PFAS", ha="center", fontsize=6.5, color="#111827")
p = fig.add_axes([0.62, 0.27, 0.27, 0.62])
cs = np.logspace(-0.5, 2, 30)
for pH, col in ((7.0, C_MIN), (5.6, C_B)):
    a = np.array([[Ktr(mn, 1e-3, c, pH) / Ktr(mn, 1e-3, 1.0, pH) for mn in MEM] for c in cs])
    p.fill_between(cs, a.min(1), a.max(1), color=col, alpha=0.35, lw=0); p.plot(cs, np.sqrt(a.min(1) * a.max(1)), color=col, lw=1)
    p.text(cs[-1] * 1.15, np.sqrt(a.min(1) * a.max(1))[-1], f"pH {pH:g}", fontsize=6, color=col, va="center")
p.set(xscale="log", yscale="log"); p.set_xlabel("NaCl (mM)", fontsize=6.5); p.set_ylabel("$K_\\mathrm{i}$ relative to 1 mM", fontsize=6.5, labelpad=1)
p.set_title("trace PFOA on bubbles", fontsize=6.5, loc="left")
p.tick_params(labelsize=6); plain(p, "y"); p.set_xticks([1, 10, 100]); p.set_xticklabels(["1", "10", "100"]); p.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUT, "toc_graphic.pdf")); fig.savefig(os.path.join(OUT, "toc_graphic.png"), dpi=300)
fig.savefig(os.path.join(OUT, "toc_graphic.tif"), dpi=300, pil_kwargs={"compression": "tiff_lzw"}); plt.close(fig)
print("done")
