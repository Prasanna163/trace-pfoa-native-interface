"""
Power of a PFOA-ONLY design (no cationic or neutral PFAS: sourcing not yet confirmed, 2026-11-13).

Observables: log10 K_i of trace PFOA in bubbles at NaCl 0.1/1/10/100 mM, at pH 7 (and optionally pH 5.6), n replicates.
All values relative to (1 mM, pH 7); every picture has one free offset (K0).
Families fitted to the data:
  A  flat (k = 1)
  B  log K = alpha log10(f I) + o, pH-independent (Le-type), alpha free in [0, 1] (k = 2)
  C  native-charge CR interface, four laboratory-calibrated members (interface_ensemble.py) x charge scale 0.1-10,
     pH dependence included (k = 3: offset, scale, member)
Decision: B or C must beat A by Delta AIC > 4; then the lower AIC of B and C.
Truths: A, A + salting-out, B (alpha 0.654, 0.3), C members E1-E4, C weak (Takahashi zeta, no pH effect),
        C steep (Li-like: twice the E4 response in ln K).
Also prints the registered PFOA predictions (pH 5.6 and 7, NaCl and CaCl2) from the ensemble.
Run: python power_pfoa_only.py -> results_power_pfoa_only.txt
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


MEMBERS = {"E1 Creux": (0.0188, 9.40, 0.12, 3.51), "E2 Yang": (0.0281, 8.74, -0.47, 3.07),
           "E3 Takahashi+Najafi": (0.0395, 7.80, -0.38, 2.81), "E4 all labs": (0.0238, 8.52, 0.49, 3.35)}
SALTS = np.array([1e-4, 1e-3, 1e-2, 1e-1])
PHS = (7.0, 5.6)


def pmem(v, scale=1.0):
    return {"Ns": scale * v[0] / 6.022e5, "Koh": 10 ** v[1], "Kh": 10 ** v[2], "Kca": 10 ** v[3], "m": 1.0, "CS": np.inf}


def phi0(p, pH, nacl=0.0, cacl2=0.0):
    return solve(pH, p, nacl_M=nacl, cacl2_M=cacl2, bg_M=2.5e-6)[1]


def shapeC(v, scale):
    p = pmem(v, scale)
    ref = phi0(p, 7.0, 1e-3)
    return {pH: np.array([-(phi0(p, pH, I) - ref) / np.log(10) for I in SALTS]) for pH in PHS}


def davies_f(I):
    s = np.sqrt(I); return 10 ** (-0.5 * (s / (1 + s) - 0.2 * I))


def shapeB(a):
    v = a * np.log10(davies_f(SALTS) * SALTS); v = v - v[1]
    return {pH: v.copy() for pH in PHS}


# ------------------------------------------------------------------ registered predictions
say("REGISTERED PFOA PREDICTIONS (trace, bubbles), K relative to 1 mM NaCl at the same pH")
say(f"{'member':22s}{'pH 7: 0.1/10/100 mM':>24s}{'pH 5.6: 0.1/10/100 mM':>26s}{'K(pH5.6)/K(pH7) at 1/10 mM':>28s}"
    f"{'CaCl2/NaCl at I=1, 10 mM (pH 7)':>34s}")
for nm, v in MEMBERS.items():
    p = pmem(v)
    row = {}
    for pH in PHS:
        ph = [phi0(p, pH, I) for I in SALTS]
        row[pH] = [np.exp(-(x - ph[1])) for x in ph]
    pr = [np.exp(-(phi0(p, 5.6, I) - phi0(p, 7.0, I))) for I in (1e-3, 1e-2)]
    ca = [np.exp(-(phi0(p, 7.0, cacl2=I / 3) - phi0(p, 7.0, I))) for I in (1e-3, 1e-2)]
    say(f"{nm:22s}{' / '.join(f'{row[7.0][i]:.2f}' for i in (0, 2, 3)):>24s}"
        f"{' / '.join(f'{row[5.6][i]:.2f}' for i in (0, 2, 3)):>26s}{' / '.join(f'{x:.2f}' for x in pr):>28s}"
        f"{' / '.join(f'{x:.2f}' for x in ca):>34s}")
b = shapeB(0.654)[7.0]
say(f"{'B (Le 2021, alpha .654)':22s}{' / '.join(f'{10**b[i]:.2f}' for i in (0, 2, 3)):>24s}"
    f"{' / '.join(f'{10**b[i]:.2f}' for i in (0, 2, 3)):>26s}{'1.00 / 1.00':>28s}{'4-12 (Le 2022)':>34s}")
say(f"{'A':22s}{'1 / 1 / 1':>24s}{'1 / 1 / 1':>26s}{'1.00 / 1.00':>28s}{'1':>34s}")
say("CaCl2 band for C including the model-free Takahashi MgCl2 estimate: 1.1 to 4.7 (see model_build_regulated_interface.md)")

# ------------------------------------------------------------------ candidate grids
SC = np.logspace(-1, 1, 17)
CGRID = []
for v in MEMBERS.values():
    for s in SC:
        CGRID.append(shapeC(v, s))
BGRID = [shapeB(a) for a in np.linspace(0, 1, 41)]


def vec(shape, phs):
    return np.concatenate([shape[pH] for pH in phs])


TRUTHS = {"A exact": {pH: np.zeros(4) for pH in PHS},
          "A + salting-out": {pH: 0.3 * (SALTS - 1e-3) for pH in PHS},
          "B alpha 0.654": shapeB(0.654), "B alpha 0.3": shapeB(0.3)}
for nm, v in MEMBERS.items():
    TRUTHS["C " + nm.split()[0]] = shapeC(v, 1.0)
zt = (np.array([-35, -23, -20, -17.0]) - (-23)) / 25.69 / np.log(10)
TRUTHS["C weak (Takahashi zeta)"] = {pH: zt.copy() for pH in PHS}
e4 = shapeC(MEMBERS["E4 all labs"], 1.0)
TRUTHS["C steep (2x E4)"] = {pH: 2 * e4[pH] for pH in PHS}

rng = np.random.default_rng(23)
NSIM = 4000
for phs, nm_d in (((7.0,), "pH 7 only"), ((7.0, 5.6), "pH 7 + pH 5.6")):
    G_C = np.array([vec(g, phs) for g in CGRID]); G_B = np.array([vec(g, phs) for g in BGRID])
    for nrep in (3, 5):
        for s in (0.15, 0.25):
            say()
            say(f"DESIGN: NaCl 0.1/1/10/100 mM, {nm_d}, {nrep} replicates, noise {s} log10  "
                f"({4*len(phs)*nrep} runs). Fraction assigned: A / B / C")
            se = s / np.sqrt(nrep)
            for tn, tr in TRUTHS.items():
                t = vec(tr, phs)
                cnt = {"A": 0, "B": 0, "C": 0}
                Y = t[None, :] + rng.normal(0, se, (NSIM, len(t)))
                ssA = np.sum((Y - Y.mean(1, keepdims=True)) ** 2, 1)

                def ssr(G):
                    R = Y[:, None, :] - G[None, :, :]
                    R = R - R.mean(2, keepdims=True)
                    return np.sum(R ** 2, 2).min(1)
                ssB, ssC = ssr(G_B), ssr(G_C)
                aA, aB, aC = ssA / se**2 + 2, ssB / se**2 + 4, ssC / se**2 + 6
                best = np.where(aB < aC, 1, 2)
                bestv = np.minimum(aB, aC)
                dec = np.where(bestv < aA - 4, best, 0)
                frac = [np.mean(dec == k) for k in range(3)]
                say(f"   {tn:26s} {frac[0]:.3f} / {frac[1]:.3f} / {frac[2]:.3f}")
open(os.path.join(HERE, "results_power_pfoa_only.txt"), "w", encoding="utf-8").write("\n".join(OUT))
