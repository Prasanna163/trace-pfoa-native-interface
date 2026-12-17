"""Manuscript MD figure: PFOA monolayers with Na+ and Ca2+ counter-ions, plus the slab-corrected full monolayer.
Reads the text outputs of 29/30, 33 and 34 for every run; writes figures/fig_md_coverage.pdf and .png (two-column width).
Usage: python 45_md_figure.py
"""
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LB = 0.715                               # Bjerrum length (nm), as in the model
RT = 8.314 * 298.15 * 1e3 * 1e-6         # mN/m per umol/m2
ONE = dict(gamma=0.067, tilt=48.3, contact=0.044)   # single PFOA: Trag-Zahn tilt, default-torsion contact (paper Table)


def num(p, t):
    m = re.search(p, t)
    assert m, p
    return float(m.group(1))


def plate_fraction(x, mu, h):
    """Counter-ions only between two planes 2h apart (point ions): fraction within x of a plane (as 33/37)."""
    lo, hi = 1e-9, np.pi / 2 - 1e-12
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if mid * np.tan(mid) < h / mu else (lo, mid)
    a = 0.5 * (lo + hi)
    return 1 - np.tan(a * (1 - np.clip(x, 0, h) / h)) / np.tan(a)


assert abs(plate_fraction(0.2, 0.2, 500) - 0.5) < 0.01


def load(job, z):
    r = lambda f: open(os.path.join(HERE, "runs", job, f), encoding="utf-8").read()
    cov, rep, det = r("coverage_results.txt"), r("report_numbers.txt"), r("detail_numbers.txt")
    rows = re.findall(r"^\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)$", rep, re.M)
    d = dict(z=z, gamma=num(r"Gamma ([\d.]+) umol", cov), area=num(r"area per PFOA ([\d.]+) nm2", rep),
             mu=num(r"Gouy-Chapman length ([\d.]+)", rep), h=num(r"head planes ([\d.]+) nm apart", rep) / 2,
             tilt=num(r"tilt: mean ([\d.]+) deg", rep), tilt_sd=num(r"standard deviation ([\d.]+) deg", rep),
             contact=num(r"heads with a Na\+ within 0.35 nm: ([\d.]+)", rep),
             st=num(r"surface tension ([\d.]+) \+/-", cov), st_err=num(r"surface tension [\d.]+ \+/- ([\d.]+)", cov),
             life=num(r"episodes, mean (\d+) ps", det),
             dist=np.array([float(a[0]) for a in rows]), md=np.array([float(a[1]) for a in rows]),
             pb=np.array([float(a[2]) for a in rows]))
    d["xi"] = 2 * np.pi * z ** 3 * LB ** 2 / d["area"]
    far = d["dist"] >= 0.2
    d["dev0"], d["dev_far"] = d["md"][0] - d["pb"][0], np.max(np.abs(d["md"][far] - d["pb"][far]))
    return d


water = num(r"surface tension ([\d.]+) \+/-", open(os.path.join(HERE, "runs", "C00", "coverage_results.txt")).read())
water3dc = num(r"C00_3dc surface tension 5-20 ns: ([\d.]+)", open(os.path.join(HERE, "runs", "rest_3dc_analysis.log")).read())
NA = {j: load(j, 1) for j in ("C04", "C16", "C36")}
CA = {j: load(j + "_Ca", 2) for j in ("C04", "C36")}
S3 = load("C36_3dc", 1)
for d in list(NA.values()) + list(CA.values()):
    d["Pi"] = water - d["st"]
S3["Pi"] = water3dc - S3["st"]
assert abs(NA["C36"]["Pi"] - 19.1) < 0.05 and abs(CA["C36"]["Pi"] - 4.2) < 0.05 and abs(S3["Pi"] - 18.2) < 0.1

COL = {"C04": "#0284c7", "C16": "#7c3aed", "C36": "#dc2626"}
LAB = {"C04": "4 per face", "C16": "16 per face", "C36": "36 per face"}
GREY, INK = "#6b7280", "#111827"
plt.rcParams.update({"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5, "legend.fontsize": 6,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6, "lines.linewidth": 1.0, "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.0))
G = np.array([NA[j]["gamma"] for j in NA])
gg = np.linspace(0, 2.6, 60)


def tag(a, s):
    a.text(-0.26, 1.08, s, transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")


# a: tilt
a = ax[0, 0]
a.errorbar(G, [NA[j]["tilt"] for j in NA], yerr=[NA[j]["tilt_sd"] for j in NA], fmt="o-", color=INK, ms=3.5, capsize=2, lw=0.8, label="Na$^+$")
a.plot([CA[j]["gamma"] for j in CA], [CA[j]["tilt"] for j in CA], "D", color="#d97706", ms=4, label="Ca$^{2+}$")
a.plot(ONE["gamma"], ONE["tilt"], "s", color=GREY, ms=3.5, label="one PFOA")
a.set(xlabel="surface excess (µmol m$^{-2}$)", ylabel="tilt from surface normal (°)", ylim=(0, 72), xlim=(-0.05, 2.6))
a.set_title("Crowding straightens the chains", loc="left")
a.legend(frameon=False, loc="lower left")
tag(a, "a")

# b: contact
a = ax[0, 1]
k = np.sum(G * np.array([NA[j]["contact"] for j in NA])) / np.sum(G ** 2)
a.plot(gg, 100 * k * gg, "--", color=GREY, lw=0.8, label=f"Na$^+$ fit, {100 * k:.0f}% per µmol m$^{{-2}}$")
for j in NA:
    a.plot(NA[j]["gamma"], 100 * NA[j]["contact"], "o", color=COL[j], ms=4.5)
for j in CA:
    a.plot(CA[j]["gamma"], 100 * CA[j]["contact"], "D", color=COL[j], ms=4.5, mfc="white", mew=1.2)
a.plot(ONE["gamma"], 100 * ONE["contact"], "s", color=GREY, ms=3.5)
a.plot([], [], "o", color=INK, ms=4, label="Na$^+$"); a.plot([], [], "D", color=INK, mfc="white", ms=4, label="Ca$^{2+}$")
a.set(xlabel="surface excess (µmol m$^{-2}$)", ylabel="heads touching a counter-ion (%)", ylim=(0, 90), xlim=(-0.05, 2.6))
a.set_title("Ca$^{2+}$ binds even sparse heads", loc="left")
a.legend(frameon=False, loc="upper left")
tag(a, "b")

# c: profiles against Poisson-Boltzmann
a = ax[0, 2]
x = np.linspace(0, 1.6, 161)
for j, d in NA.items():
    a.plot(x, plate_fraction(x, d["mu"], d["h"]), "-", color=COL[j], lw=0.9)
    a.plot(d["dist"], d["md"], "o", color=COL[j], ms=3.5, label=f"Na$^+$, {LAB[j]}")
for j, d in CA.items():
    a.plot(x, plate_fraction(x, d["mu"], d["h"]), "--", color=COL[j], lw=0.9)
    a.plot(d["dist"], d["md"], "D", color=COL[j], ms=3.5, mfc="white", mew=1.0, label=f"Ca$^{{2+}}$, {LAB[j]}")
a.plot([], [], "-", color=GREY, label="Poisson–Boltzmann (lines)")
a.set(xlabel="distance below mean head plane (nm)", ylabel="PFOA charge neutralised (fraction)", ylim=(0, 1.03), xlim=(0, 1.6))
a.set_title("Ca$^{2+}$ departs from mean field", loc="left")
a.legend(frameon=False, loc="lower right", fontsize=5.2, handlelength=1.2, borderaxespad=0.1)
tag(a, "c")

# d: deviation from mean field against coupling
a = ax[1, 0]
a.axvspan(0.06, 0.08, color="#16a34a", alpha=0.25, lw=0)
a.axvspan(0.48, 0.64, color="#d97706", alpha=0.25, lw=0)
a.text(0.1, 0.335, "bubble\ncharge,\nNa$^+$", ha="left", va="top", fontsize=5.2, color="#15803d")
a.text(0.7, 0.335, "bubble\ncharge,\nCa$^{2+}$", ha="left", va="top", fontsize=5.2, color="#b45309")
for j, d in NA.items():
    a.plot(d["xi"], d["dev_far"], "o", color=COL[j], ms=4.5)
for j, d in CA.items():
    a.plot(d["xi"], d["dev_far"], "D", color=COL[j], ms=4.5, mfc="white", mew=1.2)
a.plot([], [], "o", color=INK, ms=4, label="Na$^+$"); a.plot([], [], "D", color=INK, mfc="white", ms=4, label="Ca$^{2+}$")
a.set(xscale="log", xlim=(0.04, 80), ylim=(0, 0.35), xlabel="coupling parameter Ξ", ylabel="largest gap to mean field (>0.2 nm)")
a.set_title("Mean field holds at bubble charge", loc="left")
a.legend(frameon=False, loc="center right")
tag(a, "d")

# e: surface pressure
a = ax[1, 1]
a.plot(gg, gg * RT, "--", color=GREY, lw=0.8, label="ideal ΓRT")
a.errorbar(G, [NA[j]["Pi"] for j in NA], yerr=[NA[j]["st_err"] for j in NA], fmt="o-", color=INK, ms=3.5, capsize=2, lw=0.8, label="Na$^+$")
a.errorbar([CA[j]["gamma"] for j in CA], [CA[j]["Pi"] for j in CA], yerr=[CA[j]["st_err"] for j in CA], fmt="D", color="#d97706", ms=4, capsize=2, label="Ca$^{2+}$")
a.errorbar(S3["gamma"] + 0.06, S3["Pi"], yerr=S3["st_err"], fmt="s", color=INK, mfc="white", ms=3.5, capsize=2, label="Na$^+$, slab-corrected")
a.set(xlabel="surface excess (µmol m$^{-2}$)", ylabel="surface pressure (mN m$^{-1}$)", xlim=(-0.05, 2.6), ylim=(0, 21))
a.set_title("Ca$^{2+}$ removes the repulsion", loc="left")
a.legend(frameon=False, loc="upper left")
tag(a, "e")

# f: contact lifetimes
a = ax[1, 2]
xs = np.arange(3)
w = 0.36
a.bar(xs - w / 2, [NA[j]["life"] for j in NA], w, color="#64748b", label="Na$^+$")
a.bar([0 + w / 2, 2 + w / 2], [CA[j]["life"] for j in CA], w, color="#d97706", label="Ca$^{2+}$")
for xx, v in list(zip(xs - w / 2, [NA[j]["life"] for j in NA])) + list(zip([w / 2, 2 + w / 2], [CA[j]["life"] for j in CA])):
    a.text(xx, v * 1.15, f"{v:.0f}", ha="center", fontsize=5.5)
a.set_yscale("log")
a.set(ylim=(10, 2e4), ylabel="mean contact lifetime (ps)", xlabel="PFOA per face")
a.set_xticks(xs, ["4", "16", "36"])
a.set_title("Na$^+$ visits; Ca$^{2+}$ stays", loc="left")
a.legend(frameon=False, loc="upper left")
tag(a, "f")

fig.tight_layout(w_pad=1.2, h_pad=1.4)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(HERE, "figures", f"fig_md_coverage.{ext}"), dpi=300)
print("wrote fig_md_coverage.pdf/.png; Xi Na", [round(NA[j]['xi'], 2) for j in NA], "Ca", [round(CA[j]['xi'], 1) for j in CA],
      "dev_far Na", [round(NA[j]['dev_far'], 2) for j in NA], "Ca", [round(CA[j]['dev_far'], 2) for j in CA])
