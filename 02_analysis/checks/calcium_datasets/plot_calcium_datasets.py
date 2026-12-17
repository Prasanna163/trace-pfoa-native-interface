"""Figure: measured tension points vs model curves (member E4) for the three labs. -> fig_calcium_datasets.png"""
import os
import sys
import runpy
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
M = runpy.run_path(os.path.join(HERE, "test_calcium_datasets.py"), run_name="lib")
curve, COND, MEMBERS = M["curve"], M["COND"], M["MEMBERS"]
v = MEMBERS["E4 all labs"]
A_NA = float(sys.argv[1]) if len(sys.argv) > 1 else None
VARS = [("V1 registered", dict(Gm=4e-6, a_na=0.0, a_ca=None, Kh=0.0), ":"),
        ("V2 + K_h 15 + K_Na 0.82 (fixed constants)", dict(Gm=2.63e-6, a_na=-0.65, a_ca=2.12, Kh=15.0, KNa=0.82), "-")]
if A_NA is not None:
    VARS.append((f"same, a_Na fitted on Le A ({A_NA:+.2f})", dict(Gm=2.63e-6, a_na=A_NA, a_ca=2.12, Kh=15.0, KNa=0.82), "--"))
PANELS = [("Le 2022: Na-PFOA in NaCl", "Le A"), ("Le 2022: Ca-PFOA in CaCl2", "Le C"),
          ("Le 2022: Na-PFOA in NaCl + CaCl2", "Le E"), ("Alraigi 2026: PFOA acid", "Alraigi")]
cols = plt.rcParams["axes.prop_cycle"].by_key()["color"]
fig, axs = plt.subplots(2, 2, figsize=(11, 8.5), sharey=True)
for ax, (title, key) in zip(axs.flat, PANELS):
    conds = [c for c in COND if c[1].startswith(key)]
    for i, (ds, lab, na, ca, counter, pH, Cm, gam, g0, kind) in enumerate(conds):
        c = cols[i % len(cols)]
        g0 = g0 if g0 else float(np.mean(gam[Cm <= 1.01e-6]))
        short = lab.split(", ", 1)[1] if ", " in lab else lab
        ax.semilogx(Cm, gam, "o", color=c, ms=5, label=short)
        Cf = np.logspace(-7, np.log10(Cm.max()) + 0.05, 50)
        for vn, kw, ls in VARS:
            ax.semilogx(Cf, g0 - curve(v, na, ca, counter, pH or 6.0, Cf, dict(kw, prot="apparent")), ls, color=c, lw=1.2)
    ax.set_title(title, fontsize=10); ax.set_ylim(20, 75); ax.set_xlabel("PFOA (M)")
    ax.legend(fontsize=7, loc="lower left")
for ax in axs[:, 0]:
    ax.set_ylabel("surface tension (mN/m)")
fig.suptitle("Points: measured.  Dotted: v0.9 C-OH as registered.  Solid: + MD crowding, Ca head binding 15 /M, Na 0.82 /M"
             + ("\nDashed: same with a_Na fitted on Le A only" if A_NA is not None else ""), fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig_calcium_datasets.png"), dpi=150)
