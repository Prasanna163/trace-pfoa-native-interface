"""
Choose the decision margin for the trace-level experiment so that false detection of B or C when A is true < 5%,
while keeping power against B and C variants. Same flexible pictures as model_freeze_analysis.py section 8.
Design: anion, cation, neutral PFAS; NaCl 0.1, 1, 10, 100 mM; 3 replicates. Noise s = 0.15 and 0.25 log10.
Rules compared: AIC (pick lowest), AIC with margin m (B or C must beat A by m), BIC (penalty k ln n).
Run: python decision_margin.py -> results_decision_margin.txt
"""
import os
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
P_NAT = np.array([np.log10(0.0322e-6), 9.41, -3.00])
SALTS = np.array([0.1, 1.0, 10.0, 100.0])
rng = np.random.default_rng(7)
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def phi_nat(salt_mM, scale=1.0, pH=7.0):
    Ns, Koh, Kh = scale * 10 ** P_NAT[0], 10 ** P_NAT[1], 10 ** P_NAT[2]
    c = salt_mM + 2.5e-3 + 1000 * (10 ** -pH + 10 ** -(14 - pH))

    def resid(phi):
        xoh = Koh * 10 ** -(14 - pH) * np.exp(-phi); xh = Kh * 10 ** -pH * np.exp(phi)
        return np.sqrt(8 * EPS * R * T * c) * np.sinh(phi / 2) - F * Ns * (xoh - xh) / (1 + xoh + xh)
    return brentq(resid, -30, 45)


def davies_f(I):
    s = np.sqrt(I); return 10 ** (-0.5 * (s / (1 + s) - 0.2 * I))


def shapeB(a):
    v = np.array([(davies_f(s / 1000) * s / 1000) ** a for s in SALTS]); return np.log10(v / v[1])


def shapeC(sol, scale):
    z = {"anion": -1, "cation": 1}[sol]
    v = np.array([np.exp(z * phi_nat(s, scale)) for s in SALTS]); return np.log10(v / v[1])


SC = np.logspace(-1, 1, 41); AL = np.linspace(0, 1, 41)
CG = {sol: np.array([shapeC(sol, sc) for sc in SC]) for sol in ("anion", "cation")}
BG = np.array([shapeB(a) for a in AL])
TRUTH = {
    "A exact": {s: np.zeros(4) for s in ("anion", "cation", "neutral")},
    "A + salting-out": {s: np.log10(10 ** (0.3 * SALTS / 1000) / 10 ** (0.3 * 1e-3)) for s in ("anion", "cation", "neutral")},
    "B exact": {"anion": shapeB(0.654), "cation": shapeB(0.654), "neutral": np.zeros(4)},
    "B alpha 0.3": {"anion": shapeB(0.3), "cation": shapeB(0.3), "neutral": np.zeros(4)},
    "B cation flat": {"anion": shapeB(0.654), "cation": np.zeros(4), "neutral": np.zeros(4)},
    "C exact": {"anion": shapeC("anion", 1), "cation": shapeC("cation", 1), "neutral": np.zeros(4)},
    "C charge x0.5": {"anion": shapeC("anion", 0.5), "cation": shapeC("cation", 0.5), "neutral": np.zeros(4)},
    "C charge x2": {"anion": shapeC("anion", 2), "cation": shapeC("cation", 2), "neutral": np.zeros(4)},
}
# Added 2026-11-13 (bubble_synthesis.py): C taken directly from measured bubble zeta, psi = zeta, at 0.1/1/10/100 mM.
# Creux 2007 pH 7: -48, -38, -20.6, -5.8 mV (100 mM extrapolated at the measured slope).
# Takahashi 2005 pH 5.8: -35, -23, -20, -17 mV (flattest laboratory; 100 mM extrapolated).
for nm, zz in (("C zeta Creux", [-48, -38, -20.6, -5.8]), ("C zeta Takahashi", [-35, -23, -20, -17])):
    la = (np.array(zz) - zz[1]) / 25.69 / np.log(10)
    TRUTH[nm] = {"anion": la, "cation": -la, "neutral": np.zeros(4)}
WANT = {k: k[0] for k in TRUTH}


def ssr_flat(y):
    return np.sum((y - y.mean()) ** 2)


def ssr_grid(y, grid):
    r = y[None, :, :] - grid[:, :, None]
    r = r - r.mean(axis=(1, 2), keepdims=True)
    return np.sum(r ** 2, axis=(1, 2))


def scores(y, s):
    sA = sum(ssr_flat(y[k]) for k in y)
    sB = ssr_grid(y["anion"], BG).min() + ssr_grid(y["cation"], BG).min() + ssr_flat(y["neutral"])
    sC = (ssr_grid(y["anion"], CG["anion"]) + ssr_grid(y["cation"], CG["cation"])).min() + ssr_flat(y["neutral"])
    return {"A": sA / s**2, "B": sB / s**2, "C": sC / s**2}, {"A": 0, "B": 2, "C": 1}


def decide(chi, k, rule, nobs):
    if rule == "AIC":
        sc = {p: chi[p] + 2 * k[p] for p in chi}; return min(sc, key=sc.get)
    if rule.startswith("AIC+"):
        m = float(rule[4:]); sc = {p: chi[p] + 2 * k[p] for p in chi}
        best = min(("B", "C"), key=lambda p: sc[p])
        return best if sc[best] < sc["A"] - m else "A"
    if rule == "BIC":
        sc = {p: chi[p] + k[p] * np.log(nobs) for p in chi}; return min(sc, key=sc.get)


RULES = ["AIC", "AIC+2", "AIC+4", "AIC+6", "BIC"]
NREP = 3; NSIM = 3000
for s in (0.15, 0.25):
    say(f"Noise s = {s} log10, {NREP} replicates, {NSIM} simulations per truth. Fraction assigned to the intended picture:")
    say(f"{'truth':18s}" + "".join(f"{r:>9s}" for r in RULES))
    for name, tr in TRUTH.items():
        hits = {r: 0 for r in RULES}
        for _ in range(NSIM):
            y = {sol: tr[sol][:, None] + rng.normal(0, s, (4, NREP)) for sol in tr}
            chi, k = scores(y, s)
            for r in RULES:
                hits[r] += decide(chi, k, r, 3 * 4 * NREP) == WANT[name]
        say(f"{name:18s}" + "".join(f"{hits[r]/NSIM:9.3f}" for r in RULES))
    say()
open(os.path.join(HERE, "results_decision_margin.txt"), "w", encoding="utf-8").write("\n".join(OUT))
