"""Figure for the fix-combinations report (member E4): Le A (Na) and Le C (Ca) tension curves, free-acid low-pH sets.
-> 05_findings/fix_combinations/fig_fix_combinations.png"""
import os, sys, json, runpy
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coh_q import Mq as M
HERE = os.path.dirname(os.path.abspath(__file__))
FIND = os.path.abspath(os.path.join(HERE, "..", "..", "..", "05_findings", "fix_combinations"))
C = runpy.run_path(os.path.join(HERE, "combos.py"), run_name="lib")
v = M["MEMBERS"]["E4 all labs"]; COND = M["COND"]
lp = json.load(open(os.path.join(HERE, "lowpH_a.json")))["a_by_member"]["E4 all labs"]
VAR = [("C-OH registered", dict(Gm=4e-6, a_na=0.0, a_ca=None, Kh=0.0, prot="intrinsic"), "0.6", ":"),
       ("C-OH + attraction (a 1.9) + Ca 15 /M", dict(Gm=2.47e-6, a_na=1.9, a_ca=None, Kh=15.0, prot="intrinsic"), "C0", "-"),
       ("same + Na head binding 0.82 /M", dict(Gm=2.47e-6, a_na=1.9, a_ca=None, Kh=15.0, KNa=0.82, prot="intrinsic"), "C2", "--")]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
cols = plt.cm.viridis(np.linspace(0, 0.9, 6))
for k, (panel, axx, labs) in enumerate((("A", ax[0], ["Le A: Na-PFOA, NaCl 0 mM, CaCl2 0 mM", "Le A: Na-PFOA, NaCl 50 mM, CaCl2 0 mM", "Le A: Na-PFOA, NaCl 500 mM, CaCl2 0 mM"]),
                                        ("C", ax[1], ["Le C: Ca-PFOA, NaCl 0 mM, CaCl2 0 mM", "Le C: Ca-PFOA, NaCl 0 mM, CaCl2 10 mM", "Le C: Ca-PFOA, NaCl 0 mM, CaCl2 150 mM"]))):
    for j, lab in enumerate(labs):
        c = [x for x in COND if x[1] == lab][0]
        ds, _, na, ca, counter, pH, Cm, gam, g0, kind = c
        g0 = C["g0_of"](c); col = plt.cm.plasma(0.15 + 0.3 * j)
        axx.plot(Cm, g0 - gam, "o", color=col, ms=5, label=lab.split(": ")[1].replace(", CaCl2 0 mM", "").replace("NaCl 0 mM, ", ""))
        Cf = np.logspace(-7, np.log10(Cm.max()) + 0.1, 60)
        for name, kw, cc, ls in VAR:
            axx.plot(Cf, M["curve"](v, na, ca, counter, pH or 6.0, Cf, kw), ls, color=col, lw=1.3, alpha=0.9)
        axx.plot(Cf, C["b_curve"](na, ca, counter, Cf, 0.0, True), "-.", color=col, lw=0.9, alpha=0.6)
    axx.set_xscale("log"); axx.set_xlabel("PFOA (M)"); axx.set_ylabel("surface pressure (mN/m)"); axx.set_ylim(-1, 50)
    axx.set_title(f"Le et al. 2022 Fig. 1{panel}: {'Na' if panel=='A' else 'Ca'}-PFOA")
    axx.legend(fontsize=7, loc="upper left")
ax[0].text(0.03, 0.70, "dotted: C-OH registered\nsolid: + attraction a 1.9 + Ca 15/M\ndashed: + Na binding 0.82/M\ndash-dot: Picture B (Le's own fit)", transform=ax[0].transAxes, ha="left", va="top", fontsize=7)
# free acid
L = runpy.run_path(os.path.join(HERE, "lowpH_fit.py"), run_name="lib")
for (nm, Cm, Pi, sd), col in zip(L["SETS"], ("C3", "C1", "C4")):
    ax[2].errorbar(Cm, Pi, yerr=sd if sd > 1 else None, fmt="o" if len(Cm) > 1 else "s", color=col, ms=5, label=nm)
Cf = np.logspace(-6, -1.9, 60)
for a, ls, lab in ((0.0, ":", "a = 0, Gm 4 (registered)"), (lp, "-", f"a = {lp:+.2f} (fitted here), Gm 2.47"), (1.9, "--", "a = +1.9 (v0.6 MD)")):
    kw = dict(Gm=4e-6 if a == 0 else 2.47e-6, a_na=a, a_ca=None, Kh=0.0, prot="intrinsic")
    ax[2].plot(Cf, M["curve"](v, 0, 0, "H", None, Cf, kw), ls, color="k", lw=1.2, label=lab)
ax[2].set_xscale("log"); ax[2].set_xlabel("PFOA free acid (M), no salt"); ax[2].set_ylabel("surface pressure (mN/m)")
ax[2].set_title("Low-pH (free acid) cross-check"); ax[2].legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(FIND, "fig_fix_combinations.png"), dpi=150)
print("ok")
