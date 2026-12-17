"""
Model 1b (2026-11-24): picture C (C-OH) + image-charge self-energy (S) + PFOA's own charge at finite coverage.

Both terms already live in beyond_mean_field.solve2:
  S      surface ion gains g = (l_B/4z)(1 - e^(-2 kappa z)); K0 -> K0 e^g, site constants rescaled (no new parameter; z = head depth)
  self   adsorbed PFOA enters the surface charge, F*Gamma_PFAS, with a Langmuir cap Gamma_max = 4e-6 mol/m2 (always in the
         model; it only matters at mg/L and above, which no earlier test reached)
Calibration is unchanged in kind and touches none of the test data: interface constants refit to the same bubble zeta
(Creux, Yang, Takahashi, Najafi + Yang Ca shifts) per member; K0 refit to Lyu 2020's six transport points.
Variants: MF (= registered C-OH), S with z = 0 (upper bound) and z = 0.3 nm.

Tests (05_findings/model_testing_data, none used in calibration):
  T1 bubble zeta: Elmahdy 2008, Jia 2013 (1 mM KCl), Oliveira 2011 (10 mM NaCl), Li & Somasundaran 1991 (NaCl series)
  T2 Brusseau & Van Glubt 2019 surface-tension K (Burns 2021 Table 2), reproduced the way they computed it: synthetic
     isotherm Gamma(C) from the model at 0.5-1000 mg/L (below the CMC), gamma(C) by Gibbs integration, Szyszkowski fit
     gamma = gamma0 - b ln(1 + C/a), K = Gamma/C from the fit at 0.1 mg/L. Gibbs factor x is applied the same way in
     synthesis and fit, so it cancels (they used x = 2 in DI, x = 1 in salt; for a model-generated curve that is consistent).
  T3 trace predictions (1 ug/L): ratios to 1 mM at pH 7 and 5.6, and K(100 mM)/K0 (can exceed 1 only with S).
shortcut: no counterion (Stern) binding to adsorbed PFOA, KCl and NaNO3 treated as NaCl, BV2019 pH unknown (5.6 and 7 bracket),
          their measured concentration range unknown (0.5-1000 mg/L assumed; Sec. T2 reports a 0.1-300 mg/L check).
Run: python model1b.py -> results_model1b.txt
"""
import os
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
_src = open(os.path.join(HERE, "beyond_mean_field.py"), encoding="utf-8").read().split('say(f"Bjerrum length')[0]
exec(_src)
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


VARS = {"MF (C-OH, registered)": {}, "1b: S z=0": {"S": 1, "z": 0.0}, "1b: S z=0.3 nm": {"S": 1, "z": 0.3}}
FITS = {}
say("CALIBRATION (bubble zeta per member; K0 on Lyu 2020 only). chi2 = bubble fit cost x 2; AICc on Lyu")
for vn, v in VARS.items():
    for mn, sets in MEMBERS.items():
        x, cost, vv = calibrate(sets, v)
        p, bgC = unpack(x)
        b = blind(p, vv)
        FITS[(vn, mn)] = (p, vv, b)
        say(f"  {vn:22s}{mn:16s} chi2 {2*cost:7.1f}  K0 {b['K0']*100:.4f} cm  Lyu AICc {b['aicc']:6.2f}  Li chi2 {b['c2']:6.1f}"
            f"  pH7 K(.1/10/100)/K(1) {b['p7'][0]:.2f}/{b['p7'][1]:.2f}/{b['p7'][2]:.2f}  pH5.6 10,100 {b['p5'][0]:.2f}/{b['p5'][1]:.2f}")

# ---------------------------------------------------------------- T1 bubble zeta
ZETA = {("Elmahdy 2008", 1.0): [(3.1, 1.4, 5), (5.3, -19, 5), (7.7, -27, 5), (9.9, -34, 5)],
        ("Jia 2013", 1.0): [(3.5, 1.6, 2), (6.5, -5.8, 2)],
        ("Oliveira 2011", 10.0): [(4, -40, 3), (6, -47, 3), (8, -65, 3)],
        ("Li 1991", 100.0): [(5, -28, 10), (7, -40, 10), (9, -50, 10)],
        ("Li 1991", 10.0): [(5, -40, 10), (7, -55, 10), (9, -70, 10)],
        ("Li 1991", 0.01): [(5, -55, 10), (7, -75, 10), (9, -88, 10)]}
say()
say("T1. BUBBLE ZETA (mV), independent data, pH <= 10. Range over E1-E4; chi2 with the stated reading uncertainty")
for vn in VARS:
    c2, n = 0.0, 0
    for (src, c), pts in ZETA.items():
        row = []
        for pH, z, e in pts:
            ps = [zeta2(pH, FITS[(vn, mn)][0], FITS[(vn, mn)][1], nacl_M=c / 1000) for mn in MEMBERS]
            c2 += ((np.mean(ps) - z) / e) ** 2; n += 1
            row.append(f"pH {pH:g}: {z:+.0f} vs {min(ps):+.0f}..{max(ps):+.0f}")
        say(f"  {vn:22s}{src:14s}{c:6g} mM  " + ";  ".join(row))
    say(f"  {vn:22s}chi2 (ensemble mean) {c2:.0f} over {n} points")

# ---------------------------------------------------------------- T2 Brusseau & Van Glubt 2019 pipeline
BV = {"DI": (0.0, 0.0, 2.3), "0.01 M NaCl": (0.01, 0.0, 17), "0.1 M NaCl": (0.1, 0.0, 87), "0.01 M CaCl2": (0.0, 0.01, 170)}


def szk(c, g0, b, a):
    return g0 - b * np.log1p(c / a)


def bv_K(p, v, K0, nacl_M, cacl2_M, pH, cgrid):
    """K (um) at 0.1 mg/L from a Szyszkowski fit to the model's own surface-tension curve; plus the model's true K there"""
    lc = np.log(cgrid / MW)                                                      # mol/m3
    G = np.array([solve2(pH, p, v, nacl_M=nacl_M, cacl2_M=cacl2_M, bg_M=2.5e-6, C=np.exp(l), K0=K0)[1] for l in lc])
    gam = -R * T * np.concatenate(([0.0], np.cumsum(0.5 * (G[1:] + G[:-1]) * np.diff(lc)))) * 1e3  # mN/m, relative
    (g0, bb, a), _ = curve_fit(szk, np.exp(lc), gam, p0=(0.0, max(-gam[-1], 1e-3) / 3, np.exp(lc[len(lc) // 2])),
                               bounds=([-5, 1e-6, 1e-6], [5, 100, 1e4]), maxfev=20000)
    cs = 0.1 / MW
    Kfit = bb / (R * T * 1e3) / (a + cs) * 1e6                                    # m -> um  (Gamma = b C/(RT (a+C)))
    Ktrue = solve2(pH, p, v, nacl_M=nacl_M, cacl2_M=cacl2_M, bg_M=2.5e-6, C=cs, K0=K0)[1] / cs * 1e6
    return Kfit, Ktrue, gam[-1]


say()
say("T2. BRUSSEAU & VAN GLUBT 2019: K at 0.1 mg/L from a Szyszkowski fit to the model's surface-tension curve (um)")
say("    data: DI 2.3, 0.01 M NaCl 17, 0.1 M NaCl 87, 0.01 M CaCl2 170;  ratios to 0.01 M NaCl: DI 0.135, 0.1 M 5.1, CaCl2 10.0")
for rng, cg in (("0.5-1000 mg/L", np.logspace(np.log10(0.5), 3, 28)), ("0.1-300 mg/L", np.logspace(-1, np.log10(300), 28))):
    say(f"  measured-range assumption {rng}")
    for vn in VARS:
        for pH in (5.6, 7.0):
            res = {}
            for mn in MEMBERS:
                p, vv, b = FITS[(vn, mn)]
                res[mn] = {k: bv_K(p, vv, b["K0"], na, ca, pH, cg) for k, (na, ca, _) in BV.items()}
            fit = np.array([[res[m][k][0] for k in BV] for m in MEMBERS]); tru = np.array([[res[m][k][1] for k in BV] for m in MEMBERS])
            rf = fit / fit[:, [1]]; rt = tru / tru[:, [1]]
            say(f"    {vn:22s}pH {pH}: fitted K " + ", ".join(f"{k} {fit[:,i].min():.1f}-{fit[:,i].max():.1f}" for i, k in enumerate(BV))
                + " | ratios (fit) DI " + f"{rf[:,0].min():.3f}-{rf[:,0].max():.3f}, 0.1M {rf[:,2].min():.2f}-{rf[:,2].max():.2f}, Ca {rf[:,3].min():.2f}-{rf[:,3].max():.2f}"
                + " | ratios (true trace-0.1 mg/L) 0.1M " + f"{rt[:,2].min():.2f}-{rt[:,2].max():.2f}, Ca {rt[:,3].min():.2f}-{rt[:,3].max():.2f}")

# ---------------------------------------------------------------- T3 trace
say()
say("T3. TRACE (1 ug/L): K(100 mM)/K0 at pH 7 (Buckley 2022 and Vo 2023 sit at or above 1; BV2019 0.1 M at 1.2-1.5 x K0)")
for vn in VARS:
    r = []
    for mn in MEMBERS:
        p, vv, b = FITS[(vn, mn)]
        r.append(K2(p, vv, 1e-3, 100.0, b["K0"]) / (b["K0"] * 100))            # K2 in cm, K0 in m
    say(f"  {vn:22s}K(100 mM)/K0 {min(r):.2f}-{max(r):.2f}")
open(os.path.join(HERE, "results_model1b.txt"), "w", encoding="utf-8").write("\n".join(OUT))
