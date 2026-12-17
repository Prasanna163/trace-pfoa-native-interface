"""Na+ against Ca2+ counter-ions at two PFOA coverages: one comparison figure and table.
Reads the outputs of 30/33/34 for C04, C36, C04_Ca, C36_Ca and C00. Usage (any folder): python 42_calcium_figure.py
Writes figures/calcium_comparison.png and calcium_comparison_numbers.txt in 15_simulations."""
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = lambda j, f: open(os.path.join(HERE, "runs", j, f), encoding="utf-8").read()
num = lambda pat, s: float(re.search(pat, s).group(1))
GAMMA_RT = {"C04": 0.67, "C36": 5.92}  # ideal Gamma RT (mN/m), as in coverage_comparison_numbers.txt
st0 = num(r"surface tension ([\d.]+)", R("C00", "coverage_results.txt"))

D = {}
for cov in ("C04", "C36"):
    for ion, job in (("Na+", cov), ("Ca2+", cov + "_Ca")):
        rep, det, res = R(job, "report_numbers.txt"), R(job, "detail_numbers.txt"), R(job, "coverage_results.txt")
        D[cov, ion] = dict(
            contact=num(r"heads with a Na\+ within 0.35 nm: ([\d.]+)", rep),
            ion_bound=num(r"Na\+ ions within 0.35 nm of any head: ([\d.]+)", rep),
            bridge=num(r"heads touched by each such Na\+: ([\d.]+)", rep),
            life=num(r"episodes, mean (\d+) ps", det),
            partners=num(r"distinct Na\+ partners per head over the window: mean ([\d.]+)", det),
            Pi=st0 - num(r"surface tension ([\d.]+)", res),
            Pi_err=num(r"surface tension [\d.]+ \+/- ([\d.]+)", res),
            tilt=num(r"tilt: mean ([\d.]+) deg", rep),
            depth=num(r"head depth \(nm\): ([\d.]+)", res),
            lat10=np.mean([float(v) for v in re.findall(r"10 ns ([\d.]+)", det)]))

rows = [("heads with the counter-ion within 0.35 nm", "contact", "{:.3f}"),
        ("counter-ions within 0.35 nm of a head", "ion_bound", "{:.3f}"),
        ("heads touched by each such counter-ion", "bridge", "{:.2f}"),
        ("mean contact lifetime (ps)", "life", "{:.0f}"),
        ("distinct partners per head over 15 ns", "partners", "{:.1f}"),
        ("surface pressure vs C00 (mN/m)", "Pi", "{:.1f}"),
        ("head depth (nm)", "depth", "{:.2f}"),
        ("mean tilt (deg)", "tilt", "{:.1f}"),
        ("lateral RMS displacement at 10 ns (nm)", "lat10", "{:.2f}")]
cols = [("C04", "Na+"), ("C04", "Ca2+"), ("C36", "Na+"), ("C36", "Ca2+")]
lines = [f"{'quantity':<44}" + "".join(f"{c + ' ' + i:>13}" for c, i in cols)]
lines += [f"{lab:<44}" + "".join(f"{fmt.format(D[c][k]):>13}" for c in cols) for lab, k, fmt in rows]
lines.append(f"ideal Gamma RT (mN/m): C04 {GAMMA_RT['C04']}, C36 {GAMMA_RT['C36']}; pure-water tension (C00) {st0} mN/m")
txt = "\n".join(lines)
print(txt)
open(os.path.join(HERE, "calcium_comparison_numbers.txt"), "w", encoding="utf-8").write(txt + "\n")

COL = {"Na+": "#2563eb", "Ca2+": "#d97706"}
LAB = {"Na+": "Na$^+$", "Ca2+": "Ca$^{2+}$"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#6b7280"})
fig, ax = plt.subplots(2, 2, figsize=(9.6, 7.0), dpi=150)
x = np.arange(2)
w = 0.36
panels = [("contact", "(a) PFOA heads with a counter-ion in contact", "fraction of heads", False, "{:.2f}"),
          ("life", "(b) how long a contact lasts", "mean contact lifetime (ps)", True, "{:.0f}"),
          ("bridge", "(c) heads held by one contacting ion", "heads per contacting ion", False, "{:.2f}"),
          ("Pi", "(d) surface pressure of the monolayer", "$\\Pi$ (mN/m)", False, "{:.1f}")]
for a, (key, title, ylab, logy, fmt) in zip(ax.ravel(), panels):
    for k, ion in enumerate(("Na+", "Ca2+")):
        v = [D[c, ion][key] for c in ("C04", "C36")]
        b = a.bar(x + (k - 0.5) * (w + 0.02), v, w, color=COL[ion], label=LAB[ion], zorder=2)
        for r, val in zip(b, v):
            a.annotate(fmt.format(val), (r.get_x() + r.get_width() / 2, val), xytext=(0, 3),
                       textcoords="offset points", ha="center", va="bottom", fontsize=9, color="#111827")
    if key == "Pi":
        for i, c in enumerate(("C04", "C36")):
            a.hlines(GAMMA_RT[c], i - 0.42, i + 0.42, colors="#6b7280", linestyles="--", lw=1.2, zorder=3)
        a.annotate("ideal $\\Gamma RT$", (1.42, GAMMA_RT["C36"]), xytext=(2, 0), textcoords="offset points",
                   va="center", fontsize=8.5, color="#4b5563")
    if key == "bridge":
        a.axhline(1, color="#9ca3af", lw=1, ls=":", zorder=1)
    if logy:
        a.set_yscale("log")
        a.set_ylim(10, 2e4)
    else:
        a.set_ylim(0, max(D[c][key] for c in cols) * 1.22)
    a.set_xticks(x, ["C04: 6.25 nm$^2$ per PFOA", "C36: 0.69 nm$^2$ per PFOA"])
    a.set_title(title, loc="left", fontsize=10.5)
    a.set_ylabel(ylab)
    a.grid(axis="y", color="#e5e7eb", lw=0.8, zorder=0)
ax[0, 0].legend(frameon=False, loc="upper left")
fig.tight_layout()
out = os.path.join(HERE, "figures", "calcium_comparison.png")
fig.savefig(out)
print("wrote", out)
