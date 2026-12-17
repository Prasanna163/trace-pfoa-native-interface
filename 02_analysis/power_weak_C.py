"""
Power of the registered decision rule (Delta AIC > 4) when picture C is weak, i.e. the interface potential follows the
flattest measured bubble zeta curve (Takahashi 2005), and two remedies:
  (1) more replicates; (2) a shape-free C family: anion = s(c), cation = -s(c), neutral flat, s free at 0.1/10/100 mM
      (3 parameters). This tests only C's defining signature (opposite responses of anion and cation, neutral flat).
Same A and B families as decision_margin.py. Run: python power_weak_C.py -> results_power_weak_C.txt
"""
import os
import sys
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "decision_margin.py"), encoding="utf-8").read().split("SC = np.logspace")[0])
SALTS = np.array([0.1, 1.0, 10.0, 100.0])
rng = np.random.default_rng(11)
SC = np.logspace(-1, 1, 41); AL = np.linspace(0, 1, 41)
CG = {sol: np.array([shapeC(sol, sc) for sc in SC]) for sol in ("anion", "cation")}
BG = np.array([shapeB(a) for a in AL])
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def ssr_flat(y):
    return np.sum((y - y.mean()) ** 2)


def ssr_grid(y, grid):
    r = y[None, :, :] - grid[:, :, None]
    r = r - r.mean(axis=(1, 2), keepdims=True)
    return np.sum(r ** 2, axis=(1, 2))


def ssr_free_antisym(ya, yc):
    # anion = s + a0, cation = -s + c0 with s(1 mM) = 0: per-level least squares on the half-difference
    d = (ya - ya.mean(axis=1, keepdims=True).mean()) - (yc - yc.mean(axis=1, keepdims=True).mean())
    best = np.inf
    # closed form: offsets a0, c0 free, s free at 3 levels -> fit (ya_i - a0) = s_i, (yc_i - c0) = -s_i
    A = []
    for i in range(4):
        for j in range(ya.shape[1]):
            row = np.zeros(5); row[0] = 1
            if i != 1: row[2 + [0, None, 1, 2][i]] = 1
            A.append(row)
    for i in range(4):
        for j in range(yc.shape[1]):
            row = np.zeros(5); row[1] = 1
            if i != 1: row[2 + [0, None, 1, 2][i]] = -1
            A.append(row)
    A = np.array(A); y = np.concatenate([ya.ravel(), yc.ravel()])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return np.sum((y - A @ coef) ** 2)


def decide(y, s, family, m=4.0):
    sA = sum(ssr_flat(y[k]) for k in y) / s**2
    sB = (ssr_grid(y["anion"], BG).min() + ssr_grid(y["cation"], BG).min() + ssr_flat(y["neutral"])) / s**2
    if family == "registered":
        sC = ((ssr_grid(y["anion"], CG["anion"]) + ssr_grid(y["cation"], CG["cation"])).min() + ssr_flat(y["neutral"])) / s**2; kC = 1
    else:
        sC = (ssr_free_antisym(y["anion"], y["cation"]) + ssr_flat(y["neutral"])) / s**2; kC = 3
    sc = {"A": sA, "B": sB + 4, "C": sC + 2 * kC}
    best = min(("B", "C"), key=lambda p: sc[p])
    return best if sc[best] < sc["A"] - m else "A"


zz = np.array([-35, -23, -20, -17.0]); la = (zz - zz[1]) / 25.69 / np.log(10)
zc = np.array([-48, -38, -20.6, -5.8]); lc = (zc - zc[1]) / 25.69 / np.log(10)
TR = {"A exact": {s: np.zeros(4) for s in ("anion", "cation", "neutral")},
      "B exact": {"anion": shapeB(0.654), "cation": shapeB(0.654), "neutral": np.zeros(4)},
      "C exact (CR)": {"anion": shapeC("anion", 1), "cation": shapeC("cation", 1), "neutral": np.zeros(4)},
      "C zeta Creux": {"anion": lc, "cation": -lc, "neutral": np.zeros(4)},
      "C zeta Takahashi": {"anion": la, "cation": -la, "neutral": np.zeros(4)}}
NSIM = 2000
for s in (0.15, 0.25):
    say(f"Noise {s} log10. Fraction assigned to the intended picture (rule Delta AIC > 4):")
    say(f"{'truth':18s}" + "".join(f"{f'{fam[:5]} n={n}':>14s}" for fam in ("registered", "free") for n in (3, 5, 8)))
    for nm, tr in TR.items():
        row = []
        for fam in ("registered", "free"):
            for n in (3, 5, 8):
                hit = 0; wrong = 0
                for _ in range(NSIM):
                    y = {sol: tr[sol][:, None] + rng.normal(0, s, (4, n)) for sol in tr}
                    d = decide(y, s, fam)
                    hit += d == nm[0]; wrong += d not in (nm[0], "A")
                row.append(f"{hit/NSIM:.3f}/{wrong/NSIM:.3f}")
        say(f"{nm:18s}" + "".join(f"{r:>14s}" for r in row))
    say("   (each cell: correct / wrongly assigned to the other non-A picture)")
    say()
open(os.path.join(HERE, "results_power_weak_C.txt"), "w", encoding="utf-8").write("\n".join(OUT))
