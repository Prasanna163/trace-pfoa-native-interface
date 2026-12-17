"""Neutral-PFOA equation of state: Pi(Gamma) from runs N09-N49 and a Frumkin fit.

Run after each N run has surften.txt, which comes from the tension step:
  for j in N09 N16 N25 N36 N49; do bash 30_coverage_job.sh $j 2; done
Then:
  python 50_neutral_eos.py

Pi = gamma(C00, water only) - gamma(N).
gamma = (#Surf*SurfTen in bar nm) / 2 surfaces * 0.1 mN/m.
Fit, as in the v0.9 SI Frumkin section: Pi = -Gm R T [ln(1 - theta) + a theta^2], theta = Gamma/Gm, a > 0 = attraction.
Two free constants (Gm, a), weighted by the block errors.

Writes:
  runs/neutral_eos.txt
  02_analysis/checks/fix_combinations/md_eos_fit.json ({"Gm": umol/m2, "a": -})
"""
import os, json
import numpy as np
from scipy.optimize import least_squares

SIM = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(os.path.dirname(SIM), "02_analysis", "checks", "fix_combinations", "md_eos_fit.json")
RT = 8.314 * 298.15  # J/mol
RUNS = {"N09": 9, "N16": 16, "N25": 25, "N36": 36, "N49": 49}


def gamma(job):
    """Tension (mN/m) and its error for one run, or None if surften.txt is missing."""
    f = os.path.join(SIM, "runs", job, "surften.txt")
    if not os.path.exists(f):
        return None
    v, e = map(float, open(f).read().split()[:2])
    return v / 2 * 0.1, e / 2 * 0.1


def box_area(job):
    """Box area (nm2) read from the last line of start.gro."""
    last = open(os.path.join(SIM, "runs", job, "start.gro")).read().strip().splitlines()[-1].split()
    return float(last[0]) * float(last[1])


g0, e0 = gamma("C00")
rows = []
for job, n in RUNS.items():
    g = gamma(job)
    if g is None:
        print(f"{job}: no surften.txt yet")
        continue
    G = n / box_area(job) / 0.6022  # umol/m2
    rows.append((job, G, g0 - g[0], np.hypot(e0, g[1]), g[0]))

lines = [f"water reference C00: gamma {g0:.2f} +- {e0:.2f} mN/m",
         "job  Gamma(umol/m2)  gamma(mN/m)  Pi(mN/m)  err"]
lines += [f"{j}  {G:.2f}  {g:.2f}  {p:.2f}  {e:.2f}" for j, G, p, e, g in rows]


def model(p, G):
    Gm, a = p
    th = np.clip(G / Gm, 0, 0.999)
    return -Gm * 1e-6 * RT * (np.log(1 - th) + a * th ** 2) * 1e3  # mN/m


if len(rows) >= 3:
    G = np.array([r[1] for r in rows])
    P = np.array([r[2] for r in rows])
    E = np.maximum([r[3] for r in rows], 0.3)
    best = None
    # Gm must exceed the densest coverage; start from several (Gm, a) pairs
    for Gm0 in (G.max() * 1.05, 3.5, 4.5, 6.0):
        for a0 in (-2.0, 0.0, 1.5):
            r = least_squares(lambda p: (model(p, G) - P) / E, [max(Gm0, G.max() * 1.02), a0],
                              bounds=([G.max() * 1.001, -10], [20, 10]))
            if best is None or r.cost < best.cost:
                best = r
    Gm, a = best.x
    chi2 = 2 * best.cost
    J = best.jac
    cov = np.linalg.pinv(J.T @ J) * max(chi2 / max(len(G) - 2, 1), 1)
    sGm, sa = np.sqrt(np.diag(cov))
    lines.append(f"Frumkin fit: Gm {Gm:.2f} +- {sGm:.2f} umol/m2, a {a:+.2f} +- {sa:.2f}, chi2 {chi2:.2f} (n={len(G)})")
    lines.append("compare: v0.6 F-att Gm 2.47, a +1.9; low-pH tension a +1.93..+1.99 (Gm fixed 2.47)")
    lines.append("decision rule: a >= ~1.5 with Gm ~2.5 confirms one attraction for all ions; a <= 0 rules it out")
    json.dump(dict(Gm=round(float(Gm), 4), a=round(float(a), 4), sGm=float(sGm), sa=float(sa), chi2=float(chi2),
                   runs=[r[0] for r in rows], source="15_simulations/setup/50_neutral_eos.py"), open(OUT, "w"), indent=1)
    lines.append(f"wrote {OUT}")
else:
    lines.append("fewer than 3 runs done: no fit")

txt = "\n".join(lines)
print(txt)
open(os.path.join(SIM, "runs", "neutral_eos.txt"), "w").write(txt + "\n")
