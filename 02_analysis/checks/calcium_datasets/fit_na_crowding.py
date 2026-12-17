"""
Reported separately from the fixed-constant tests: ONE fitted constant, then held-out tests.

The fixed-constant runs leave every Na-only tension curve 10-30x too weak, while Ca curves pass with the MD Ca
crowding constant (a_Ca +2.12) and Ca-acetate head binding (15 /M). The term that differs between the two is the
lateral interaction a at high coverage: MD gives a_Na = -0.65 (net repulsive), a_Ca = +2.12.
Here a_Na is fitted on ONE set only, Le 2022 panel A (Na-PFOA in 0-500 mM NaCl), all else fixed as in
'V2 + Kh15 + KNa0.82' (Gamma_m 2.63, a_Ca 2.12, K_h 15, K_Na 0.82). Held out: Alraigi (DI, NaCl, CaCl2),
Zhou (four waters), Le C and E (Ca curves; a_Na does not enter while Ca is present), the Ca/Na gains, Rong's
Szyszkowski pair and the trace-level column ratios (Li 2021, Rong columns).
Outputs: results_fit_na_crowding.txt
"""
import os
import sys
import runpy
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
M = runpy.run_path(os.path.join(HERE, "test_calcium_datasets.py"), run_name="lib")
curve, run, summarize, ca_gain, MEMBERS, COND, OUT, say = M["curve"], M["run"], M["summarize"], M["ca_gain"], M["MEMBERS"], M["COND"], M["OUT"], M["say"]

BASE = dict(Gm=2.63e-6, a_ca=2.12, Kh=15.0, KNa=0.82)
leA = [c for c in COND if c[1].startswith("Le A")]


def sse(a_na):
    tot = []
    for mn, v in MEMBERS.items():
        s = 0.0
        for ds, lab, na, ca, counter, pH, Cm, gam, g0, kind in leA:
            g0 = float(np.mean(gam[Cm <= 1.01e-6]))
            P = curve(v, na, ca, counter, 6.0, Cm, dict(BASE, a_na=a_na, prot="apparent"))
            s += np.sum((P - (g0 - gam)) ** 2)
        tot.append(s)
    n = sum(len(c[6]) for c in leA)
    return np.sqrt(np.array(tot) / n)


if __name__ == "__main__":
    OUT.clear()
    say("FIT of a_Na on Le 2022 panel A only (RMSE in mN/m over its 46 points, member range)")
    grid = [-0.65, 0.0, 0.5, 1.0, 1.25, 1.5, 1.75, 2.0]
    rm = {}
    for a in grid:
        rm[a] = sse(a)
        say(f"  a_Na = {a:+.2f}:  RMSE {rm[a].min():.2f}-{rm[a].max():.2f}")
    best = min(grid, key=lambda a: rm[a].mean())
    fine = np.linspace(best - 0.2, best + 0.2, 5)
    for a in fine:
        rm[a] = sse(a)
        say(f"  a_Na = {a:+.2f}:  RMSE {rm[a].min():.2f}-{rm[a].max():.2f}")
    best = float(min(rm, key=lambda a: rm[a].mean()))
    say(f"  best a_Na = {best:+.2f} (MD value -0.65; MD Ca value +2.12)")
    VAR = {f"V2 + Kh15 + KNa0.82, a_Na fitted {best:+.2f}": dict(BASE, a_na=best)}
    res = run(variants=VAR)
    summarize(res, "HELD-OUT TESTS with the fitted a_Na (Le A is the training set; everything else held out)")
    ca_gain(res, "CALCIUM-SPECIFIC TEST with the fitted a_Na")
    r2 = run(prot="intrinsic", variants=VAR)
    ca_gain(r2, "same, protonation 'intrinsic' for the acid sets")
    open(os.path.join(HERE, "results_fit_na_crowding.txt"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
