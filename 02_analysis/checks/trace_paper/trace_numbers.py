"""Every trace number in the v1.0 ES&T text, recomputed with the minimal model (17 Dec 2026).
Minimal model = C-OH members E1-E4 (v0.9) + Frumkin lattice Gamma_m 2.47 umol/m2, a = +1.9 (v0.6 MD 'F-att', all counter-ions)
+ Ca head binding K_h 15 /M (Ca acetate log K1 1.18).  K0 refitted per member on Lyu's six points (combos.py, attraction v06, K_h 15).
Nothing is fitted to any number printed here.  -> trace_numbers.json, trace_numbers.txt"""
import os, sys, json, runpy
import numpy as np
from scipy.optimize import brentq, curve_fit
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
FC = os.path.abspath(os.path.join(HERE, "..", "fix_combinations"))
sys.path.insert(0, FC)
from coh_q import Mq as M
C = runpy.run_path(os.path.join(FC, "combos.py"), run_name="lib")
state, curve, MEM, MW, R, T = M["state"], M["curve"], M["MEMBERS"], M["g"]["MW"], M["R"], M["T"]
RES = json.load(open(os.path.join(FC, "combos_results.json")))
OUT, J = [], {}
say = lambda s="": (print(s, flush=True), OUT.append(s))
KW = {"min": dict(Gm=2.47e-6, a_na=1.9, a_ca=None, Kh=15.0, prot="intrinsic"),
      "reg": dict(Gm=4e-6, a_na=0.0, a_ca=None, Kh=0.0, prot="intrinsic")}
K0 = {"min": {r["member"]: r["K0_cm"] for r in RES if r["picture"] == "C-OH" and r["attraction"] == "v06" and float(r["Kh"]) == 15.0},
      "reg": {r["member"]: r["K0_cm"] for r in RES if r["picture"] == "C-OH" and r["attraction"] == "none" and float(r["Kh"]) == 0.0}}
mems = list(MEM)
V = lambda m, mn: (*MEM[mn][:4], K0[m][mn])
def Ktr(m, mn, cmg, na_mM, pH, ca_M=0.0, C_override=None):
    c = cmg / MW
    return state(V(m, mn), na_mM / 1000, ca_M, c, "Na", pH, **KW[m])["G"] / c * 100   # cm
rng = lambda xs: (float(min(xs)), float(max(xs)))
def rep(name, xs, f="{:.3g}"):
    lo, hi = rng(xs); J[name] = [lo, hi]; say(f"{name}: " + f.format(lo) + " to " + f.format(hi))

for m in ("min", "reg"):
    say(f"===== {m} =====")
    rep(f"{m} K0 um", [K0[m][mn] * 1e4 for mn in mems])
    # Li six ratios at pH 7 and chi2 (pH 5.6 values are in combos_results)
    for pH in (5.6, 7.0):
        lis, chis, chi5 = [], [], {k: [] for k in range(6)}
        for mn in mems:
            K = {}
            for salt, I in C["LI"]:
                na, ca = (I, 0.0) if salt == "NaCl" else (0.0, I / 3000)
                K[(salt, I)] = Ktr(m, mn, 6.8e-3, na, pH, ca)
            li = [K[x] / K[y] for _, x, y in C["RAT"]]
            r2 = [((np.log10(a) - np.log10(o)) / 0.08) ** 2 for a, o in zip(li, C["LI_MEAS"])]
            lis.append(li); chis.append(sum(r2))
            for k in range(6): chi5[k].append(sum(r2) - r2[k])
        lis = np.array(lis)
        for k, (nm, _, _) in enumerate(C["RAT"]): rep(f"{m} Li pH{pH} {nm}", lis[:, k])
        rep(f"{m} Li pH{pH} chi2 six", chis)
        for k, (nm, _, _) in enumerate(C["RAT"]): rep(f"{m} Li pH{pH} chi2 five (drop {nm})", chi5[k])
    say("Li measured: " + ", ".join(f"{nm} {x:.2f}" for (nm, _, _), x in zip(C["RAT"], C["LI_MEAS"])))
    # salt exponents, pH 7, 1 ug/L
    for c1, c2 in ((0.8, 1.25), (80, 125), (0.08, 500)):
        rep(f"{m} salt exponent {c1}-{c2} mM pH7", [np.log(Ktr(m, mn, 1e-3, c2, 7.0) / Ktr(m, mn, 1e-3, c1, 7.0)) / np.log(c2 / c1) for mn in mems])
    rep(f"{m} Ki pH5.6/pH7 1 mM", [Ktr(m, mn, 1e-3, 1, 5.6) / Ktr(m, mn, 1e-3, 1, 7.0) for mn in mems])
    # falsifiable contrast: (10/1 at pH 7) / (10/1 at pH 5.6)
    rep(f"{m} double ratio (10/1 pH7)/(10/1 pH5.6)", [(Ktr(m, mn, 1e-3, 10, 7.0) / Ktr(m, mn, 1e-3, 1, 7.0)) / (Ktr(m, mn, 1e-3, 10, 5.6) / Ktr(m, mn, 1e-3, 1, 5.6)) for mn in mems])
    rep(f"{m} 100/1 pH7", [Ktr(m, mn, 1e-3, 100, 7.0) / Ktr(m, mn, 1e-3, 1, 7.0) for mn in mems])
    # trace check: high-coverage terms at 1 ug/L
    rep(f"{m} theta at 1 ug/L, 100 mM, pH7", [state(V(m, mn), 0.1, 0, 1e-3 / MW, "Na", 7.0, **KW[m])["G"] / KW[m]["Gm"] for mn in mems], "{:.2e}")
    # handover concentration: adsorbed PFOA charge = native charge (10 mM NaCl, pH 7 and 5.6; 1 mM pH 7)
    for na, pH in ((10, 7.0), (1, 7.0), (10, 5.6)):
        cs = []
        for mn in mems:
            def gap(lc):
                s = state(V(m, mn), na / 1000, 0.0, 10 ** lc / MW, "Na", pH, **KW[m])
                return np.log(s["G"] / max(s["nOH"] - s["nH"] - s["nCa"], 1e-20))
            cs.append(10 ** brentq(gap, -5, 3))
        rep(f"{m} handover mg/L, {na} mM pH {pH}", cs)
    # ceiling: datasets above K0
    for nm, k in (("BVG 0.1 M NaCl", 87), ("BVG 0.01 M CaCl2", 170), ("Buckley 100 mM", 72.6), ("Vo leachate", 162)):
        rep(f"{m} {nm} / K0", [k / (K0[m][mn] * 1e4) for mn in mems])
    # Buckley SDS: one fixed charge from the two low-salt points
    EPS, kB, Tb, NA = 77.9 * 8.854e-12, 1.380649e-23, 296.15, 6.02214e23
    gc = lambda c: np.sqrt(8 * EPS * kB * Tb * c * 1e3 * NA)
    BK = {0.5e-3: 2.3e-6, 10e-3: 18.7e-6}
    sig = [np.mean([gc(c + 0.075e-3) * np.sinh(np.log(K0[m][mn] / 100 / BK[c]) / 2) for c in BK]) for mn in mems]
    rep(f"{m} Buckley fixed charge e/nm2", [s / 1.602e-19 * 1e-18 for s in sig])
    rep(f"{m} Buckley model 100 mM um", [K0[m][mn] / 100 * np.exp(-2 * np.arcsinh(s / gc(0.1 + 0.075e-3))) * 1e6 for mn, s in zip(mems, sig)])

# ------------------------------------------------------------------ parity (minimal model), K in um
say("===== parity, minimal model =====")
def szk(c, g0, b, a): return g0 - b * np.log1p(c / a)
def bv(mn, na_M, ca_M, pH, cg):
    Cm = cg / MW / 1000
    Pi = curve(V("min", mn), na_M, ca_M, "Na", pH, Cm, KW["min"])
    gam = -Pi
    (g0, b, a), _ = curve_fit(szk, cg / MW, gam, p0=(0.0, max(-gam[-1], 1e-3) / 3, cg[len(cg) // 2] / MW),
                              bounds=([-5, 1e-6, 1e-6], [5, 100, 1e4]), maxfev=20000)
    return b / (R * T * 1e3) / (a + 0.1 / MW) * 1e6
BV = {"DI": (0.0, 0.0, 2.3), "0.01 M NaCl": (0.01, 0.0, 17), "0.1 M NaCl": (0.1, 0.0, 87), "0.01 M CaCl2": (0.0, 0.01, 170)}
PAR = []
for k, (na, ca, meas) in BV.items():
    vals = [bv(mn, na, ca, pH, cg) for cg in (np.logspace(np.log10(0.5), 3, 22), np.logspace(-1, np.log10(300), 22)) for pH in (5.6, 7.0) for mn in mems]
    PAR.append((f"BVG {k}", meas, rng(vals)))
for nm, meas, na, cmg in (("Ji column 10 mM", 36, 10, 1.0), ("Ji ST 10 mM", 32, 10, 1.0), ("Buckley Triton 0.5 mM", 27, 0.5, 1e-3)):
    PAR.append((nm, meas, rng([Ktr("min", mn, cmg, na, pH) * 1e4 for mn in mems for pH in (5.6, 7.0)])))
na_vo, ca_vo = 1215.6 / 22.99 + 577.2 / 39.10, 86.5 / 40.08 + 55.0 / 24.31
PAR.append(("Vo leachate", 162, rng([Ktr("min", mn, 1e-3, na_vo, 7.8, ca_vo / 1000) * 1e4 for mn in mems])))
for nm, meas, (lo, hi) in PAR:
    say(f"  {nm}: measured {meas}, model {lo:.1f}-{hi:.1f} (gm {np.sqrt(lo*hi):.1f}), meas/model {meas/np.sqrt(lo*hi):.2f}")
P = np.array([np.sqrt(lo * hi) for _, _, (lo, hi) in PAR]); Mm = np.array([x for _, x, _ in PAR])
lr = np.corrcoef(np.log10(P), np.log10(Mm))[0, 1]; rm = np.sqrt(np.mean((np.log10(P) - np.log10(Mm)) ** 2))
say(f"parity n {len(P)}, r(log) {lr:.3f}, rms log {rm:.3f}, factor {10**rm:.2f}")
J["parity"] = [dict(name=n, meas=x, lo=lo, hi=hi) for n, x, (lo, hi) in PAR]; J["parity_stats"] = dict(r_log=lr, rms_log=rm)
json.dump(J, open(os.path.join(HERE, "trace_numbers.json"), "w"), indent=1)
open(os.path.join(HERE, "trace_numbers.txt"), "w", encoding="utf-8").write("\n".join(OUT))
