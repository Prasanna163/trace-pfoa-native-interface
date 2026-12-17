"""
Local salt-sensitivity exponent  n_s = d ln K_i / d ln I  for a trace anionic PFAS, compared across pictures and data.
  Picture B (Le): n_s = alpha (constant, 0.654 for PFOA in Le 2021, applied to the activity f*I).
  Picture C: n_s = d phi / d ln I  (falls towards zero as the interface is screened), from
       - the frozen joint CR model (V0, recalibrate_joint.py) and
       - each laboratory's zeta curve directly (model-free).
  Stults 2023 (empirical, two endpoints): n_s = 0.267 averaged over 8e-5 .. 0.5 M.
  Data: Li 2021 (PFOA 6.8 ug/L, NaCl 1.5/10/30 mM) and Lyu & Brusseau 2020 (PFOA 1 mg/L, NaCl 1/5/10/100 mM).
Run: python salt_exponent.py -> results_salt_exponent.txt, fig13_salt_exponent.png
"""
import os
import sys
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
KT = 25.69
P = np.array([np.log10(0.0386e-6), 9.31, -3.00])
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def phi_C(I_M, pH=7.0, p=P):
    Ns, Koh, Kh = 10 ** p[0], 10 ** p[1], 10 ** p[2]
    c = 1000 * (I_M + 2.5e-6 + 10 ** -pH + 10 ** -(14 - pH))

    def r(phi):
        xoh = Koh * 10 ** -(14 - pH) * np.exp(-phi); xh = Kh * 10 ** -pH * np.exp(phi)
        return np.sqrt(8 * EPS * R * T * c) * np.sinh(phi / 2) - F * Ns * (xoh - xh) / (1 + xoh + xh)
    return brentq(r, -40, 45)


def davies_f(I):
    s = np.sqrt(I); return 10 ** (-0.5 * (s / (1 + s) - 0.2 * I))


I = np.logspace(-4.2, -0.3, 200)
lnKC = -np.array([phi_C(i) for i in I])                # phi here is -e psi/kT (positive for a negative surface); anion ln K = -phi
lnKB = 0.654 * np.log(davies_f(I) * I)
nC = np.gradient(lnKC, np.log(I)); nB = np.gradient(lnKB, np.log(I))

CREUX7 = [(1e-4, -48), (3e-4, -44), (1e-3, -38), (5e-3, -25), (2.8e-2, -14)]
YANG7 = [(1e-3, -34), (1e-2, -27), (1e-1, -18)]
TAKA = [(1e-4, -35), (1e-3, -23), (1e-2, -20)]


def seg(curve):
    out = []
    for (c1, z1), (c2, z2) in zip(curve[:-1], curve[1:]):
        out.append((np.sqrt(c1 * c2), (z2 - z1) / KT / np.log(c2 / c1)))
    return out


LI = [(1.5e-3, 1e-2, 2.39), (1e-2, 3e-2, 3.09 / 2.39)]
LYU = [(1e-3, 5e-3, 0.23 / 0.08), (5e-3, 1e-2, 0.56 / 0.23), (1e-2, 1e-1, 0.84 / 0.56)]
say("Local salt-sensitivity exponent n_s = d ln K / d ln I (trace anionic PFAS)")
say(f"{'ionic strength (mM)':>22s}{'C model (V0)':>14s}{'B (Le)':>9s}")
for i0 in (1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1):
    k = np.argmin(abs(I - i0)); say(f"{i0*1000:22.1f}{nC[k]:14.2f}{nB[k]:9.2f}")
say("Data (geometric-mean ionic strength of each step):")
for nm, rows in (("Li 2021", LI), ("Lyu & Brusseau 2020", LYU)):
    for c1, c2, r in rows:
        say(f"   {nm:22s} {c1*1000:5.1f}->{c2*1000:5.1f} mM: n_s = {np.log(r)/np.log(c2/c1):.2f}")
for nm, cur in (("Creux zeta pH 7", CREUX7), ("Yang zeta pH 7", YANG7), ("Takahashi zeta pH 5.8", TAKA)):
    say(f"   {nm:22s} " + ", ".join(f"{g*1000:.2g} mM: {n:.2f}" for g, n in seg(cur)))
k1, k2 = np.argmin(abs(I - 8e-5)), np.argmin(abs(I - 0.5))
avgC = (lnKC[k2] - lnKC[k1]) / np.log(I[k2] / I[k1]); avgB = (lnKB[k2] - lnKB[k1]) / np.log(I[k2] / I[k1])
say(f"Average exponent from 0.08 to 500 mM: C model {avgC:.2f}, B {avgB:.2f}, Stults 2023 empirical 0.267")
say(f"   implied K(500 mM)/K(0.08 mM): C {np.exp(lnKC[k2]-lnKC[k1]):.1f}, B {np.exp(lnKB[k2]-lnKB[k1]):.0f}, Stults {(0.5/8e-5)**0.267:.1f}")
say("Reading: B's exponent is constant by construction; C's falls as the interface is screened. Both column datasets")
say("show the exponent falling with salt (Li 0.46 -> 0.23; Lyu ~0.65-1.3 -> 0.18), and Stults' four-decade average")
say("lies close to C's. C's absolute exponent at 1-10 mM is lower than both column datasets.")

fig, ax = plt.subplots(figsize=(6.5, 4.3))
ax.semilogx(I * 1000, nC, "C0-", label="C, native charge (V0 model)")
ax.semilogx(I * 1000, nB, "C1-", label="B, Le 2021 (alpha 0.654)")
ax.axhline(0.267, color="0.5", ls=":", label="Stults 2023 empirical average")
for nm, rows, m in (("Li 2021", LI, "ks"), ("Lyu & Brusseau 2020", LYU, "k^")):
    ax.plot([np.sqrt(a * b) * 1000 for a, b, _ in rows], [np.log(r) / np.log(b / a) for a, b, r in rows], m, label=nm)
for nm, cur, m in (("Creux zeta", CREUX7, "o"), ("Yang zeta", YANG7, "D"), ("Takahashi zeta", TAKA, "v")):
    s = seg(cur); ax.plot([g * 1000 for g, _ in s], [n for _, n in s], m, color="C0", mfc="none", label=nm + " (model-free C)")
ax.set_xlabel("ionic strength (mM)"); ax.set_ylabel("d ln K_i / d ln I"); ax.set_ylim(-0.1, 1.4); ax.legend(fontsize=7)
ax.set_title("Salt sensitivity of trace anionic PFAS adsorption")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig13_salt_exponent.png"), dpi=150)
open(os.path.join(HERE, "results_salt_exponent.txt"), "w", encoding="utf-8").write("\n".join(OUT))
