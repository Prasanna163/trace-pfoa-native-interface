"""
Refinement step, after test_calcium_datasets.py.

Pattern in the misses (results_calcium_datasets.txt): every Na-only tension curve (Le A, Alraigi NaCl and DI, Zhou none and
NaCl) needs 25-100x more PFOA in the model than measured, with or without crowding, while the Ca curves come out right
once Ca is allowed to pair with the head (K_h 15 /M).  A single missing term would explain both: counter-ion binding
to the PFOA head for Na+ as well (the Stern-layer counter-ion binding of ionic surfactant monolayers).

The term is the one already used for Ca, y_Na = K_Na a_Na e^{phi0}, paired head neutral, with K_Na taken from an
independent source and not adjusted: Kralchevsky et al. 1999, Langmuir 15, 2351 (doi 10.1021/la981127t), Na+ binding
to the dodecyl sulfate monolayer, K_St = K2/K1 = 8.21e-4 m3/mol = 0.82 /M (fitted there to SDS tension data, not PFOA).
Ca keeps K_h = 15 /M (Ca-acetate).  Nothing is fitted to any PFOA data set; every set below is a held-out test.
The term is checked against the trace-level column data the model was built on (Li 2021, Rong columns) so that the
refinement does not break what already worked, and against Rong's tension pair through Rong's own Szyszkowski fit.
Outputs: results_refine_calcium_datasets.txt
"""
import os
import sys
import runpy
import numpy as np
from scipy.optimize import curve_fit

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
M = runpy.run_path(os.path.join(HERE, "test_calcium_datasets.py"), run_name="lib")
state, curve, run, summarize, ca_gain, MEMBERS = M["state"], M["curve"], M["run"], M["summarize"], M["ca_gain"], M["MEMBERS"]
R, T, MW = M["R"], M["T"], M["g"]["MW"]
OUT = M["OUT"]
say = M["say"]

KNA = 0.82
VAR = {"V1 registered (Langmuir, Gm 4)": dict(Gm=4e-6, a_na=0.0, a_ca=None, Kh=0.0, KNa=0.0),
       "V1 + Kh15 + KNa0.82": dict(Gm=4e-6, a_na=0.0, a_ca=None, Kh=15.0, KNa=KNA),
       "V2 + KNa0.82 (no Ca term)": dict(Gm=2.63e-6, a_na=-0.65, a_ca=2.12, Kh=0.0, KNa=KNA),
       "V2 + Kh15 + KNa0.82": dict(Gm=2.63e-6, a_na=-0.65, a_ca=2.12, Kh=15.0, KNa=KNA),
       "V3 + Kh15 + KNa0.82": dict(Gm=4e-6, a_na=-2.80, a_ca=1.36, Kh=15.0, KNa=KNA)}

if __name__ == "__main__":
    OUT.clear()
    res = run(variants=VAR)
    summarize(res, "REFINEMENT: + Na head binding K_Na = 0.82 /M (Kralchevsky 1999, SDS), Ca K_h 15 /M; protonation 'apparent'; Le pH 6")
    ca_gain(res, "CALCIUM-SPECIFIC TEST after refinement")
    r2 = run(prot="intrinsic", variants={k: VAR[k] for k in ("V2 + Kh15 + KNa0.82", "V3 + Kh15 + KNa0.82")})
    summarize(r2, "SENSITIVITY (acid sets): protonation 'intrinsic', pKa_s 2.2 on the local pH")
    ca_gain(r2, "CALCIUM-SPECIFIC TEST, protonation 'intrinsic'")

    # ---------------- trace-level checks: Li 2021 columns, Rong columns, Rong tension pair via Szyszkowski
    say("\n" + "=" * 140)
    say("TRACE-LEVEL CHECKS (data the registered model already met): direct K = Gamma/C")
    say("=" * 140)
    LI = {("NaCl", 1.5): (2.12, 1.03), ("NaCl", 10): (3.66, 1.06), ("NaCl", 30): (4.36, 1.03),
          ("CaCl2", 1.5): (3.55, 1.08), ("CaCl2", 10): (4.09, 1.12), ("CaCl2", 30): (4.73, 1.14)}
    SWL = 0.64; AI = (1.64 - 1 - 0.03 / SWL) / 0.00193
    lik = {k: (ru - 1 - (rs - 1) / SWL) / AI for k, (ru, rs) in LI.items()}
    RAT = [("NaCl 10/1.5", ("NaCl", 10), ("NaCl", 1.5)), ("NaCl 30/1.5", ("NaCl", 30), ("NaCl", 1.5)), ("CaCl2 30/1.5", ("CaCl2", 30), ("CaCl2", 1.5)),
           ("Ca/Na 1.5", ("CaCl2", 1.5), ("NaCl", 1.5)), ("Ca/Na 10", ("CaCl2", 10), ("NaCl", 10)), ("Ca/Na 30", ("CaCl2", 30), ("NaCl", 30))]
    say(f"{'Li 2021 (pH 5.6, 6.8 ug/L)':34s}" + "".join(f"{n:>14s}" for n, *_ in RAT) + f"{'chi2 (0.08 log)':>17s}")
    say(f"{'measured':34s}" + "".join(f"{lik[a]/lik[b]:14.2f}" for _, a, b in RAT))
    C = 6.8e-3 / MW
    for vn, kw in VAR.items():
        cells, chis = [], []
        rows = []
        for mn, v in MEMBERS.items():
            K = {}
            for salt, I in LI:
                na, ca = (I / 1000, 0.0) if salt == "NaCl" else (0.0, I / 3000)
                K[(salt, I)] = state(v, na, ca, C, "Na", 5.6, **kw)["G"] / C
            rv = [K[a] / K[b] for _, a, b in RAT]
            rows.append(rv)
            chis.append(sum(((np.log10(x) - np.log10(lik[a] / lik[b])) / 0.08) ** 2 for x, (_, a, b) in zip(rv, RAT)))
        rows = np.array(rows)
        say(f"{vn:34s}" + "".join(f"{(f'{rows[:,j].min():.2f}-{rows[:,j].max():.2f}'):>14s}" for j in range(len(RAT))) + f"{(f'{min(chis):.0f}-{max(chis):.0f}'):>17s}")

    say("\nRong 2026 columns (10 mM NaCl vs 10 mM CaCl2, pH 5, trace): measured Ca/Na about 1 (0.7-1.3, Fig. S9b);")
    say("Rong 2026 tension (Szyszkowski fit, Kai at 2.5 uM): measured Ca/Na 4.94")
    cg = np.concatenate(([0.1], np.logspace(np.log10(0.35), 1, 30)))     # Rong's points, mg/L

    def szk(c, g0, a, b):
        return g0 * (1 - a * np.log1p(c / b))

    def rong_K(cmg, gam):
        (g0, a, b), _ = curve_fit(szk, cmg, gam, p0=(72.0, 0.1, 10.0), bounds=([60, 1e-6, 1e-4], [80, 5, 1e6]), maxfev=40000)
        cs = 2.5e-3 * MW
        return g0 * 1e-3 * a * cs / (R * T * (b + cs)) / 2.5e-3 * 100

    say(f"{'variant':34s}{'columns Ca/Na (1 ug/L)':>24s}{'tension Ca/Na (Szysz.)':>26s}{'direct K at 2.5 uM':>22s}")
    for vn, kw in VAR.items():
        col, szr, dr = [], [], []
        for mn, v in MEMBERS.items():
            c1 = 1e-3 / MW
            col.append(state(v, 0.0, 0.01, c1, "Na", 5.0, **kw)["G"] / state(v, 0.01, 0.0, c1, "Na", 5.0, **kw)["G"])
            c25 = 2.5e-3
            dr.append(state(v, 0.0, 0.01, c25, "Na", 5.0, **kw)["G"] / state(v, 0.01, 0.0, c25, "Na", 5.0, **kw)["G"])
            Cm = cg / MW / 1000
            gn = 72.0 - curve(v, 0.01, 0.0, "Na", 5.0, Cm, dict(kw, prot="apparent"))
            gc = 72.0 - curve(v, 0.0, 0.01, "Na", 5.0, Cm, dict(kw, prot="apparent"))
            szr.append(rong_K(cg, gc) / rong_K(cg, gn))
        say(f"{vn:34s}{(f'{min(col):.2f}-{max(col):.2f}'):>24s}{(f'{min(szr):.2f}-{max(szr):.2f}'):>26s}{(f'{min(dr):.2f}-{max(dr):.2f}'):>22s}")
    open(os.path.join(HERE, "results_refine_calcium_datasets.txt"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
