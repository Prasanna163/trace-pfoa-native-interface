"""
Independent tests of Model 1 against literature data NOT used to fit it (2026-11-24).
Model 1 was fitted to bubble zeta of Creux, Yang, Takahashi, Najafi, Kelsall (interface constants) and Lyu 2020 (K0).
Data: 05_findings/model_testing_data/*.md (Haiku extractions, spot-checked against the source text).
Test 1: bubble zeta vs pH and salt, model psi (zeta = psi, the calibration convention), KCl treated as NaCl.
Test 2: PFOA K ratios vs electrolyte from Brusseau & Van Glubt 2019 (Water Res. 161, 17), as tabulated in Burns 2021 Table 2.
shortcut: figure-read data (+-3 to +-10 mV), no pH-adjustment ions added to ionic strength; upgrade with digitised curves.
Run: python independent_tests.py -> results_independent_tests.txt
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
mc = {"__file__": os.path.join(HERE, "model_calculator.py"), "__name__": "mc"}
exec(open(mc["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], mc)
M = mc["MEMBERS"]
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


def psi(v, salt_mM, pH, ca=0.0):
    return mc["predict"](v, salt_mM, pH, ca, 1)["psi_mV"]


ZETA = {  # (source, salt, mM): [(pH, zeta mV, +-)]
    ("Elmahdy 2008", "KCl", 1.0): [(3.1, 1.4, 5), (5.3, -19, 5), (7.7, -27, 5), (9.9, -34, 5), (11.8, -40, 5)],
    ("Jia 2013", "KCl", 1.0): [(3.5, 1.6, 2), (6.5, -5.8, 2), (10.5, -21.2, 2)],
    ("Oliveira 2011", "NaCl", 10.0): [(2, 0, 3), (4, -40, 3), (6, -47, 3), (8, -65, 3), (10, -59, 3), (12, -66, 3)],
    ("Li 1991", "NaCl", 100.0): [(3, -15, 10), (5, -28, 10), (7, -40, 10), (9, -50, 10), (11, -58, 10)],
    ("Li 1991", "NaCl", 10.0): [(3, -25, 10), (5, -40, 10), (7, -55, 10), (9, -70, 10), (11, -80, 10)],
    ("Li 1991", "NaCl", 0.01): [(3, -35, 10), (5, -55, 10), (7, -75, 10), (9, -88, 10), (11, -90, 10)],
}
say("TEST 1. Bubble zeta (data) vs Model 1 psi (E1..E4), mV. Data not used in the fit. pH > 10 is outside the calibrated range.")
for (src, salt, c), pts in ZETA.items():
    say(f"  {src}, {c:g} mM {salt}")
    for pH, z, e in pts:
        ps = [psi(v, c, pH) for v in M.values()]
        flag = "" if min(ps) - e <= z <= max(ps) + e else ("  model too negative" if max(ps) < z else "  model too weak")
        say(f"    pH {pH:4.1f}: data {z:+6.1f} +-{e:<2d} | model {min(ps):+6.1f} .. {max(ps):+6.1f}{flag}")
say("  Li 1991: no iep in pH 2-12 for NaCl, extrapolated iep ~1.5, same for all three NaCl levels.")
say("  Model iep (psi = 0) at 1 mM / 10 mM NaCl: " + "; ".join(
    f"{m.split()[0]} " + "/".join(f"{min(np.arange(1.0, 7.0, 0.05), key=lambda p: abs(psi(v, c, p))):.1f}" for c in (1.0, 10.0)) for m, v in M.items()))

say()
say("TEST 2. PFOA K vs electrolyte, Brusseau & Van Glubt 2019 (surface tension, 25 C; Burns 2021 Table 2), ratios to 0.01 M NaCl")
BV = {"DI": 2.3, "0.01 M NaCl": 17, "0.1 M NaCl": 87, "0.01 M KCl": 15, "0.01 M CaCl2": 170}
for pH in (4.0, 5.6, 7.0):
    cells = []
    for m, v in M.items():
        k10 = mc["predict"](v, 10, pH, 0, 1)["K_cm"]
        cells.append((mc["predict"](v, 100, pH, 0, 1)["K_cm"] / k10, mc["predict"](v, 0, pH, 10, 1)["K_cm"] / k10,
                      mc["predict"](v, 0.0, pH, 0, 1)["K_cm"] / k10))
    c = np.array(cells)
    say(f"  pH {pH}: model 0.1/0.01 M NaCl {c[:,0].min():.2f}-{c[:,0].max():.2f} (data {87/17:.2f}); "
        f"0.01 M CaCl2 / 0.01 M NaCl {c[:,1].min():.2f}-{c[:,1].max():.2f} (data {170/17:.1f}); "
        f"DI / 0.01 M NaCl {c[:,2].min():.3f}-{c[:,2].max():.3f} (data {2.3/17:.3f}); KCl/NaCl model 1.00 (data {15/17:.2f})")
say("  Caveats: surface-tension K comes from mM-level PFOA isotherms, where PFOA itself adds ionic strength and lowers pH in DI;")
say("  so the DI row is not a trace-level DI condition. pH of the BV2019 solutions is not given in Burns Table 2.")
open(os.path.join(HERE, "results_independent_tests.txt"), "w", encoding="utf-8").write("\n".join(OUT))


# ---------------------------------------------------------------- latest iteration (protocol v1.1 draft): C-imp alongside C-OH
# C-imp = Uematsu-type impurity charge (weak acid A + weak base B), members as in power_two_C.py (A nM, pKa, B nM); no Ca binding.
im = {"__file__": os.path.join(HERE, "impurity_charge.py"), "__name__": "im"}
exec(open(im["__file__"], encoding="utf-8").read().split('say(f"K_A')[0], im)
IMP = {"E1 Creux": (39, 5.66, 0.5), "E2 Yang": (87, 6.05, 0.2), "E3 Takahashi+Najafi": (67, 6.69, 0.3), "E4 all labs": (48, 6.01, 0.8)}
KT = 25.69


def phi_imp(v, salt_mM, pH, ca_mM=0.0):
    q = {"cA": v[0] * 1e-6, "pKa": v[1], "cB": v[2] * 1e-6}
    return im["solve_i"](pH, q, nacl_M=salt_mM * 1e-3, cacl2_M=ca_mM * 1e-3, bg_M=2.5e-6)[0]


say()
say("TEST 1 (C-imp). Bubble zeta (data) vs C-imp psi (E1..E4), mV")
for (src, salt, c), pts in ZETA.items():
    say(f"  {src}, {c:g} mM {salt}")
    for pH, z, e in pts:
        ps = [-phi_imp(v, c, pH) * KT for v in IMP.values()]
        flag = "" if min(ps) - e <= z <= max(ps) + e else ("  model too negative" if max(ps) < z else "  model too weak")
        say(f"    pH {pH:4.1f}: data {z:+6.1f} +-{e:<2d} | C-imp {min(ps):+6.1f} .. {max(ps):+6.1f}{flag}")
say("  C-imp iep at 10 mM NaCl: " + "; ".join(f"{m.split()[0]} {min(np.arange(1.0, 8.0, 0.05), key=lambda p: abs(phi_imp(v, 10.0, p))):.1f}" for m, v in IMP.items()))

say()
say("TEST 2 (C-imp). PFOA K ratios to 0.01 M NaCl (K0 cancels); data: 0.1 M NaCl 5.12, CaCl2 10.0, DI 0.135")
for pH in (4.0, 5.6, 7.0):
    c = np.array([[np.exp(phi_imp(v, 10, pH) - phi_imp(v, 100, pH)), np.exp(phi_imp(v, 10, pH) - phi_imp(v, 0, pH, 10)),
                   np.exp(phi_imp(v, 10, pH) - phi_imp(v, 0.0, pH))] for v in IMP.values()])
    say(f"  pH {pH}: C-imp 0.1/0.01 M NaCl {c[:,0].min():.2f}-{c[:,0].max():.2f}; CaCl2/NaCl {c[:,1].min():.2f}-{c[:,1].max():.2f} (screening only);"
        f" DI/NaCl {c[:,2].min():.3f}-{c[:,2].max():.3f}")
open(os.path.join(HERE, "results_independent_tests.txt"), "w", encoding="utf-8").write("\n".join(OUT))
