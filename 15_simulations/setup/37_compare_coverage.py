"""Compare the three PFOA monolayers (C04, C16, C36) with the one-molecule run. Reads only the text outputs of
29/30 (coverage_results.txt), 33 (report_numbers.txt) and 34 (detail_numbers.txt); writes figures/coverage_comparison.png
and prints the comparison table. Usage (from 15_simulations): python setup/37_compare_coverage.py
"""
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JOBS = ["C04", "C16", "C36"]
LB, NA = 0.715, 6.022e23           # Bjerrum length (nm) used by the model; Avogadro
GAMMA_ONE, TILT_ONE, ST_ONE, CONTACT_ONE = 0.067, 48.3, 68.4, 0.004   # M2_trag (one PFOA on 25 nm2), section 4e


def num(pattern, text, i=1):
    m = re.search(pattern, text)
    assert m, pattern
    return float(m.group(i))


def plate_fraction(x, mu, h):
    """Point-ion Poisson-Boltzmann, counter-ions only, two planes 2h apart: fraction within x of a plane (as 33)."""
    lo, hi = 1e-9, np.pi / 2 - 1e-12
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if mid * np.tan(mid) < h / mu else (lo, mid)
    a = 0.5 * (lo + hi)
    return 1 - np.tan(a * (1 - np.clip(x, 0, h) / h)) / np.tan(a)


assert abs(plate_fraction(0.2, 0.2, 500) - 0.5) < 0.01

ST_WATER = num(r"surface tension ([\d.]+) \+/-", open(os.path.join(HERE, "runs", "C00", "coverage_results.txt"), encoding="utf-8").read())  # pure water, same box
D = {}
for j in JOBS:
    r = lambda f: open(os.path.join(HERE, "runs", j, f), encoding="utf-8").read()
    cov, rep, det = r("coverage_results.txt"), r("report_numbers.txt"), r("detail_numbers.txt")
    rows = re.findall(r"^\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)$", rep, re.M)
    lat = re.findall(r"RMS lateral displacement \(nm\) 1 ns ([\d.]+), 5 ns ([\d.]+), 10 ns ([\d.]+)", det)
    D[j] = dict(
        gamma=num(r"Gamma ([\d.]+) umol", cov), area=num(r"area per PFOA ([\d.]+) nm2", rep),
        mu=num(r"Gouy-Chapman length ([\d.]+)", rep), gap=num(r"head planes ([\d.]+) nm apart", rep) / 2,
        depth=num(r"head depth \(nm\): ([\d.]+)", cov), cos=num(r"tilt <cos>: ([\d.]+)", cov),
        tilt=num(r"tilt: mean ([\d.]+) deg", rep), tilt_sd=num(r"standard deviation ([\d.]+) deg", rep),
        contact=num(r"heads with a Na\+ within 0.35 nm: ([\d.]+)", rep),
        contact55=num(r"cutoff 0.55 nm: heads with a Na\+ ([\d.]+)", det),
        st=num(r"surface tension ([\d.]+) \+/-", cov), st_err=num(r"surface tension [\d.]+ \+/- ([\d.]+)", cov),
        na_per_o=num(r"carboxylate O - Na\+: first peak [\d.]+ nm, first minimum [\d.]+ nm, neighbours within 0.35 nm per O ([\d.]+)", det),
        w_per_o=num(r"^job carboxylate O - water O: .* per O ([\d.]+)", det.replace("\njob", "\n\njob")) if False else
        num(r"job carboxylate O - water O: first peak [\d.]+ nm, first minimum [\d.]+ nm, neighbours within 0.35 nm per O ([\d.]+)", det),
        life=num(r"mean ([\d.]+) ps, median", det), life_med=num(r"median ([\d.]+) ps", det),
        partners=num(r"partners per head over the window: mean ([\d.]+)", det),
        lat1=np.mean([float(a[0]) for a in lat]), lat10=np.mean([float(a[2]) for a in lat]),
        hsd=np.mean([float(x) for x in re.findall(r"spread of head height \(SD\) ([\d.]+)", det)]),
        bb=num(r"fraction beyond 150 deg ([\d.]+)", det),
        dist=np.array([float(a[0]) for a in rows]), md=np.array([float(a[1]) for a in rows]), pb=np.array([float(a[2]) for a in rows]))
    d = D[j]
    d["xi"] = 2 * np.pi * LB ** 2 / d["area"]                  # coupling parameter, sigma in charges per nm2
    d["Pi"] = ST_WATER - d["st"]                                # reference: pure-water run C00
    d["ideal"] = d["gamma"] * 1e-6 * 8.314 * 298.15 * 1e3       # Gamma R T in mN/m (no counter-ions)
    beyond = d["dist"] >= 0.2
    d["dev0"] = d["md"][0] - d["pb"][0]
    d["dev_far"] = np.max(np.abs(d["md"][beyond] - d["pb"][beyond]))
    d["D2"] = d["lat1"] ** 2 / 4 * 1e-5                     # cm2/s from 1 ns RMS (2D); 1 nm2/ns = 1e-5 cm2/s

rows = [("surface excess (umol/m2)", "gamma", "{:.2f}"), ("area per PFOA (nm2)", "area", "{:.2f}"),
        ("Gouy-Chapman length (nm)", "mu", "{:.2f}"), ("coupling parameter Xi", "xi", "{:.2f}"),
        ("head depth (nm)", "depth", "{:.2f}"), ("head height SD (nm)", "hsd", "{:.2f}"),
        ("mean tilt (deg)", "tilt", "{:.1f}"), ("tilt SD (deg)", "tilt_sd", "{:.1f}"), ("<cos tilt>", "cos", "{:.2f}"),
        ("backbone angles >150 deg", "bb", "{:.3f}"),
        ("heads with Na+ <0.35 nm", "contact", "{:.3f}"), ("contact / Gamma", None, None),
        ("heads with Na+ <0.55 nm", "contact55", "{:.2f}"), ("Na+ per carboxylate O <0.35 nm", "na_per_o", "{:.3f}"),
        ("water O per carboxylate O <0.35 nm", "w_per_o", "{:.2f}"),
        ("contact lifetime mean / median (ps)", None, None), ("distinct Na+ partners per head (15 ns)", "partners", "{:.1f}"),
        ("lateral RMS 1 ns / 10 ns (nm)", None, None), ("2D diffusion from 1 ns (1e-6 cm2/s)", None, None),
        ("MD minus PB at head plane", "dev0", "{:.2f}"), ("max |MD-PB| beyond 0.2 nm", "dev_far", "{:.2f}"),
        ("surface tension (mN/m)", "st", "{:.1f}"), ("surface pressure vs pure water C00 (mN/m)", "Pi", "{:.1f}"),
        ("ideal Gamma RT (mN/m)", "ideal", "{:.2f}")]
print(f"{'quantity':52s}" + "".join(f"{j:>14s}" for j in JOBS))
for lab, key, fmt in rows:
    if key:
        vals = [fmt.format(D[j][key]) for j in JOBS]
    elif lab.startswith("contact /"):
        vals = [f"{D[j]['contact'] / D[j]['gamma']:.3f}" for j in JOBS]
    elif lab.startswith("contact lifetime"):
        vals = [f"{D[j]['life']:.0f} / {D[j]['life_med']:.0f}" for j in JOBS]
    elif lab.startswith("lateral"):
        vals = [f"{D[j]['lat1']:.2f} / {D[j]['lat10']:.2f}" for j in JOBS]
    else:
        vals = [f"{D[j]['D2'] * 1e6:.1f}" for j in JOBS]
    print(f"{lab:52s}" + "".join(f"{v:>14s}" for v in vals))

C = {"C04": "#0ea5e9", "C16": "#7c3aed", "C36": "#dc2626"}
G = np.array([D[j]["gamma"] for j in JOBS])
fig, ax = plt.subplots(2, 3, figsize=(14, 8.4), dpi=130)
a = ax[0, 0]
a.errorbar(G, [D[j]["tilt"] for j in JOBS], yerr=[D[j]["tilt_sd"] for j in JOBS], fmt="o-", color="#374151", capsize=4)
a.plot(GAMMA_ONE, TILT_ONE, "s", color="#9ca3af", label="one PFOA")
a.set(xlabel="surface excess (µmol/m²)", ylabel="tilt from upright (deg), bars = SD", title="(a) crowding stands PFOA up", ylim=(0, 75))
a.legend(frameon=False, fontsize=8)
a = ax[0, 1]
gg = np.linspace(0, 2.6, 50)
k = np.sum(G * np.array([D[j]["contact"] for j in JOBS])) / np.sum(G ** 2)
a.plot(gg, 100 * k * gg, "--", color="#9ca3af", label=f"proportional fit ({100 * k:.1f}% per µmol/m²)")
for j in JOBS:
    a.plot(D[j]["gamma"], 100 * D[j]["contact"], "o", color=C[j], ms=8, label=j)
a.plot(GAMMA_ONE, 100 * CONTACT_ONE, "s", color="#9ca3af", label="one PFOA (other torsions)")
a.set(xlabel="surface excess (µmol/m²)", ylabel="heads with Na⁺ within 0.35 nm (%)", title="(b) Na⁺ contact follows surface charge")
a.legend(frameon=False, fontsize=8)
a = ax[0, 2]
x = np.linspace(0, 1.6, 161)
for j in JOBS:
    d = D[j]
    a.plot(x, plate_fraction(x, d["mu"], d["gap"]), "-", color=C[j], lw=1.2, alpha=0.8)
    a.plot(d["dist"], d["md"], "o", color=C[j], ms=6, label=f"{j}  (Gouy-Chapman {d['mu']:.2f} nm)")
a.set(xlabel="distance below mean head plane (nm)", ylabel="fraction of PFOA charge matched by Na⁺",
      title="(c) MD points vs Poisson-Boltzmann lines", ylim=(0, 1.02))
a.legend(frameon=False, fontsize=8)
a = ax[1, 0]
for j in JOBS:
    a.plot(D[j]["xi"], D[j]["dev0"], "o", color=C[j], ms=9, label=f"{j}: head plane")
    a.plot(D[j]["xi"], D[j]["dev_far"], "^", color=C[j], ms=7, mfc="none")
a.plot([], [], "^", color="#374151", mfc="none", label="largest gap beyond 0.2 nm")
a.axvline(2 * np.pi * LB ** 2 / 44, color="#16a34a", ls=":", label="native charge, 1 per 44 nm² (Picture C)")
a.set(xscale="log", xlabel="coupling parameter Ξ = 2π l_B² σ", ylabel="MD minus Poisson-Boltzmann",
      title="(d) mean field fails only near crowded heads", ylim=(-0.02, 0.33))
a.legend(frameon=False, fontsize=8)
a = ax[1, 1]
a.errorbar(G, [D[j]["Pi"] for j in JOBS], yerr=[D[j]["st_err"] for j in JOBS], fmt="o-", color="#374151", capsize=4, label="MD (vs pure water, C00)")
a.plot(gg, gg * 1e-6 * 8.314 * 298.15 * 1e3, "--", color="#9ca3af", label="ideal ΓRT")
a.plot(gg, 2 * gg * 1e-6 * 8.314 * 298.15 * 1e3, ":", color="#9ca3af", label="ideal 2ΓRT (with counter-ions)")
a.set(xlabel="surface excess (µmol/m²)", ylabel="surface pressure (mN/m)", title="(e) surface pressure: ideal, then steep")
a.legend(frameon=False, fontsize=8)
a = ax[1, 2]
w = 0.25
xs = np.arange(3)
a.bar(xs - w, [D[j]["life"] for j in JOBS], w, color="#64748b", label="mean contact lifetime (ps)")
a.bar(xs, [D[j]["partners"] for j in JOBS], w, color="#a78bfa", label="Na⁺ partners per head in 15 ns")
a.bar(xs + w, [D[j]["D2"] * 1e7 for j in JOBS], w, color="#38bdf8", label="lateral diffusion (1e-7 cm²/s)")
a.set_xticks(xs, JOBS)
a.set(title="(f) dynamics: contacts brief, monolayer fluid")
a.legend(frameon=False, fontsize=8)
for a in ax.ravel():
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
out = os.path.join(HERE, "figures", "coverage_comparison.png")
fig.savefig(out)
print("wrote", out)
