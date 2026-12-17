"""Foam panels with the minimal model (v1.0): Buckley SDS series (fixed charge, minimal-model K0), Vo leachate band,
Brusseau & Van Glubt tension ratios through the Szyszkowski pipeline.  -> ../figures/fig_foam_buckley_min.pdf, fig_foam_bv_min.pdf"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "figures"); sys.path.insert(0, HERE)
from _lib_min import *
plt.rcParams.update({"font.size": 8, "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "font.family": "DejaVu Sans", "pdf.fonttype": 42})
C_OH, C_DAT = "#0F766E", "#1F2A37"
# Buckley
EPS, kB, Tb, NA = 77.9 * 8.854e-12, 1.380649e-23, 296.15, 6.02214e23
gc = lambda c: np.sqrt(8 * EPS * kB * Tb * c * 1e3 * NA)
BK = {0.5e-3: 2.3e-6, 10e-3: 18.7e-6}
cc = np.logspace(np.log10(3e-4), np.log10(0.2), 50)
fig, ax = plt.subplots(figsize=(3.4, 2.7))
for i, mn in enumerate(MEM):
    k0 = K0[mn] / 100
    s0 = np.mean([gc(c + 0.075e-3) * np.sinh(np.log(k0 / BK[c]) / 2) for c in BK])
    ax.plot(cc * 1e3, k0 * np.exp(-2 * np.arcsinh(s0 / gc(cc + 0.075e-3))) * 1e6, color=C_OH, lw=1, alpha=0.8, label="one fixed charge" if i == 0 else None)
ax.axhspan(min(K0.values()) * 1e4, max(K0.values()) * 1e4, color="#9CA3AF", alpha=0.3, lw=0, label="$K_0$")
ax.plot([0.5, 10, 100], [2.3, 18.7, 72.6], "o", color=C_DAT, label="measured (Buckley et al.)")
ax.set(xscale="log", yscale="log", xlabel="NaCl (mM)", ylabel="$k'$ (µm)"); ax.legend(loc="lower right")
from matplotlib.ticker import LogLocator, FuncFormatter, NullFormatter
for _a in (ax.xaxis, ax.yaxis):
    _a.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0))); _a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}")); _a.set_minor_formatter(NullFormatter())
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_foam_buckley_min.pdf")); plt.close(fig)
# Vo band: leachate (pH 7.8) / 0.5 mM NaCl (pH 5.6-7.8)
na_vo, ca_vo = 1215.6 / 22.99 + 577.2 / 39.10, 86.5 / 40.08 + 55.0 / 24.31
vo = [Ktr(mn, 1e-3, na_vo, 7.8, ca_vo / 1000) / Ktr(mn, 1e-3, 0.5, pH) for mn in MEM for pH in (5.6, 7.0, 7.8)]
print(f"Vo leachate/0.5 mM model {min(vo):.2f}-{max(vo):.2f}")
# BV ratios
BV = {"DI": (0.0, 0.0, 2.3), "N1": (0.01, 0.0, 17), "N2": (0.1, 0.0, 87), "Ca": (0.0, 0.01, 170)}
vals = {k: [] for k in BV}
for cg in (np.logspace(np.log10(0.5), 3, 22), np.logspace(-1, np.log10(300), 22)):
    for pH in (5.6, 7.0):
        for mn in MEM:
            for k, (na, ca, _) in BV.items():
                vals[k].append(bv(mn, na, ca, pH, cg))
vals = {k: np.array(v) for k, v in vals.items()}
keys = [("N2", "N1", "0.1 M / 0.01 M NaCl"), ("Ca", "N1", "CaCl$_2$ / NaCl"), ("DI", "N1", "water / NaCl")]
fig, ax = plt.subplots(figsize=(4.6, 2.7)); x = np.arange(3)
ax.bar(x - 0.2, [BV[a][2] / BV[b][2] for a, b, _ in keys], 0.36, color=C_DAT, label="measured (Brusseau & Van Glubt)")
for j, (a, b, lab) in enumerate(keys):
    r = vals[a] / vals[b]; g = np.sqrt(r.min() * r.max())
    ax.bar(j + 0.2, g, 0.36, color=C_OH, alpha=0.85, yerr=[[g - r.min()], [r.max() - g]], capsize=2, label="minimal model" if j == 0 else None)
    print(f"BV {lab}: measured {BV[a][2]/BV[b][2]:.2f}, model {r.min():.2f}-{r.max():.2f}")
r0 = vals["N2"] / vals["N1"]
ax.set_yscale("log"); ax.set_xticks(x, [k[2] for k in keys]); ax.set_ylabel("ratio of $K$"); ax.axhline(1, color="#9CA3AF", lw=0.5); ax.set_ylim(0.08, 300); ax.legend(loc="upper left", ncol=2)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_foam_bv_min.pdf")); plt.close(fig)
# Vo panel with the minimal-model band
sp = ["PFHxS", "PFOA", "6:2 FTS", "PFOS", "PFBS"]
rat = [148 / 24.6, 162 / 27.0, 151 / 24.7, 158 / 44.4, 3.16 / 4.3]
fig, ax = plt.subplots(figsize=(3.4, 2.6))
ax.axhspan(min(vo), max(vo), color=C_OH, alpha=0.2, lw=0, label="minimal model, PFOA")
ax.bar(range(5), rat, color=C_DAT, width=0.6)
ax.set_xticks(range(5), sp); ax.set_ylabel("$K$ leachate / $K$ 0.5 mM NaCl"); ax.legend(loc="upper right")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_foam_vo_min.pdf")); plt.close(fig)
