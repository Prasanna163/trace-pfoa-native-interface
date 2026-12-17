"""
Model-freeze analysis (2026-11-13). Puts the three pictures on equal footing and tests them out of sample.

Pictures
  A   self-charging only (Davies + Grahame, neutral bare interface)                  fitted: K0
  B   Le et al. 2021 mass-action model (Sci. Total Environ. 796, 148893, Eq. 5/8)
        B0  published PFOA-Na parameters, nothing fitted: Gmax 2.39 umol/m2, K 221,200 (L/mol)^(1+a), a 0.654
        B1  same, K rescaled to the transport data                                     fitted: K
        B2  K and alpha refitted                                                       fitted: K, alpha
  C   native interface charge
        CZ  native potential = Creux 2007 bubble zeta, interpolated (the earlier "MZ")   fitted: K0
        CR  charge-regulated native charge: OH- and H3O+ compete for surface sites;
            site parameters calibrated ONLY on Creux 2007 bubble zeta (pH 5, 7, 9; NaCl),
            then used self-consistently with adsorbed PFAS                              fitted: K0

Data used for fitting PFAS parameters (one laboratory, column transport, PFOA, pH 7, 0.35 mm sand):
  Lyu et al. 2018 (ES&T 52, 7745) and Lyu & Brusseau 2020 (STOTEN 713, 136744)  -- six points.
Out-of-sample test (never used in any fit):
  Lyu & Brusseau 2020 Table 1, pH 5, 6, 7(exp 5 of Lyu 2018), 8 at 10 mM NaCl, 1 mg/L PFOA.
  K_i is proportional to AWIA * Sw / (1 - Sw) because A_i = (1 - Sw) A_max (Lyu 2018 Eq. 5) and theta_w = n Sw.
Bubble zeta potentials: Creux et al. 2007 (J. Phys. Chem. C 111, 3753), Figs. 3-5, NaCl, READ FROM FIGURES (+-3 mV).

Run: python model_freeze_analysis.py  -> results_model_freeze.txt, fig8_model_freeze.png, fig9_power.png
"""
import os
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar, least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
KT = 25.69                      # mV
GM = 4e-6
MW = 414.07
OUT = []
rng = np.random.default_rng(20261113)


def say(s=""):
    print(s); OUT.append(s)


def gc(c):                      # sqrt(8 eps R T c), C/m2; c in mol/m3 of 1:1 electrolyte
    return np.sqrt(8 * EPS * R * T * max(c, 1e-12))


def kappa(c):                   # inverse Debye length, 1/m
    return np.sqrt(2 * F**2 * max(c, 1e-12) / (EPS * R * T))


# ------------------------------------------------------------------ Creux 2007 (mol/L, mV), read from figures
CREUX = {
    5: [(1e-7, -38), (1e-5, -31), (1e-4, -26), (1e-3, -17), (1e-2, -12)],
    7: [(1e-7, -64), (1e-6, -63), (4.5e-6, -61), (1e-5, -59), (6.6e-5, -52), (1e-4, -48), (3e-4, -44),
        (1e-3, -38), (5e-3, -25), (2.8e-2, -14)],
    9: [(1e-7, -70), (1e-6, -68), (1e-5, -60), (1e-4, -52), (1e-3, -32), (1e-2, -20)],
}


def background(pH):
    """1:1 background electrolyte (mol/m3) from the acid/base used to set pH, plus water ions."""
    return 1000 * (10 ** -pH + 10 ** -(14 - pH))


# ------------------------------------------------------------------ charge-regulated native interface
def sigma_native(phi, pH, p):
    """Net native charge (C/m2, positive number = negative charge). p = (log10 Ns[mol/m2], log10 K_OH, log10 K_H)."""
    Ns, Koh, Kh = 10 ** p[0], 10 ** p[1], 10 ** p[2]
    aoh = 10 ** -(14 - pH) * np.exp(-phi)          # OH- at the surface (mol/L), repelled by negative surface
    ah = 10 ** -pH * np.exp(phi)                   # H3O+ at the surface, attracted
    den = 1 + Koh * aoh + Kh * ah
    return F * Ns * (Koh * aoh - Kh * ah) / den


def solve_surface(c_salt, pH, p=None, C_pfas=0.0, K0=0.0, sigma0=0.0, z_pfas=-1):
    """Reduced potential phi (positive = negative surface) and PFAS excess.
    c_salt, C_pfas in mol/m3. Adsorbed PFAS adds charge only if anionic (z=-1); trace cations/neutrals ignored."""
    c = c_salt + background(pH) + C_pfas

    def gam(phi):
        x = K0 * C_pfas * np.exp(z_pfas * phi)
        return x / (1 + x / GM)

    def resid(phi):
        nat = sigma_native(phi, pH, p) if p is not None else 0.0
        pf = F * gam(phi) if z_pfas == -1 else 0.0
        return gc(c) * np.sinh(phi / 2) - (pf + nat + sigma0)
    phi = brentq(resid, -30.0, 45.0, xtol=1e-13, rtol=1e-12)
    return phi, gam(phi)


def zeta_from_phi(phi, c, d):
    """Potential at the shear plane at distance d (m) from the surface (Gouy-Chapman decay)."""
    return 4 * np.arctanh(np.tanh(phi / 4) * np.exp(-kappa(c) * d))


# ------------------------------------------------------------------ 1. calibrate native charge on Creux
say("=" * 92)
say("1. CHARGE-REGULATION MODEL OF THE BARE AIR-WATER INTERFACE, CALIBRATED ON BUBBLE ZETA ONLY")
say("=" * 92)
pts = [(pH, c * 1000, z) for pH, rows in CREUX.items() for c, z in rows]


C_BG = 0.0   # extra background electrolyte (mol/m3) in Creux's water; fitted below, used only for the bubble data


def zeta_model(p, d, pH, c_mM, cbg=None):
    cb = C_BG if cbg is None else cbg
    phi, _ = solve_surface(c_mM + cb, pH, p)
    return -KT * zeta_from_phi(phi, c_mM + cb + background(pH), d)


def resid_creux(x, with_d):
    p, cbg = x[:3], 10 ** x[3]
    d = 10 ** x[4] * 1e-9 if with_d else 0.0
    return np.array([(zeta_model(p, d, pH, c, cbg) - z) / 3.0 for pH, c, z in pts])


say("Parameters: site density Ns, OH- and H3O+ binding constants, and the background electrolyte of the bubble")
say("experiments (the zeta plateau below 1e-5 M shows the water was not ion-free); optionally a shear-plane distance.")
fits = {}
for with_d in (False, True):
    best = None
    for lNs in (-7, -6, -5):
        for lK in (4, 6, 8, 10):
            for lbg in (-3, -2):
                x0 = [lNs, lK, 1.0, lbg] + ([np.log10(0.3)] if with_d else [])
                lb = [-9, 0, -3, -5] + ([-1.5] if with_d else [])
                ub = [-3, 14, 8, 0] + ([1.0] if with_d else [])
                try:
                    f = least_squares(lambda x: resid_creux(x, with_d), x0, bounds=(lb, ub))
                except Exception:
                    continue
                if best is None or f.cost < best.cost:
                    best = f
    fits[with_d] = best
    x = best.x
    rms = np.sqrt(np.mean((best.fun * 3.0) ** 2))
    say(f"{'with shear plane' if with_d else 'zeta = surface potential'}: Ns = {10**x[0]*1e6:.4f} umol/m2 "
        f"({10**x[0]*6.022e23/1e18:.4f} /nm2), log K_OH = {x[1]:.2f}, log K_H = {x[2]:.2f}, background = {10**x[3]*1e3:.1f} uM"
        + (f", shear distance = {10**x[4]:.2f} nm" if with_d else "") + f";  rms {rms:.1f} mV, {len(pts)} points")
use_d = 2 * (fits[False].cost - fits[True].cost) > 4
xr = fits[True].x if use_d else fits[False].x
P_NAT = xr[:3]
C_BG = 10 ** xr[3]
D_SHEAR = (10 ** xr[4] * 1e-9) if use_d else 0.0
say(f"Adopted: {'with' if use_d else 'without'} shear plane (chi2 {2*fits[False].cost:.1f} -> {2*fits[True].cost:.1f}).")
say("Residuals by pH (model - data, mV): " + "; ".join(
    f"pH {pH}: " + " ".join(f"{zeta_model(P_NAT, D_SHEAR, pH, c*1000) - z:+.0f}" for c, z in CREUX[pH]) for pH in CREUX))
iep = brentq(lambda pH: solve_surface(1.0, pH, P_NAT)[0], 1.0, 9.0) if solve_surface(1.0, 1.0, P_NAT)[0] < 0 else None
say(f"Predicted isoelectric point at 1 mM NaCl: {'pH %.1f' % iep if iep else 'below pH 1'} (Creux report pH 3-4; not used in the fit).")
say(f"{'':10s}" + "".join(f"{c:>9g}" for c in (1e-4, 1e-3, 0.01, 0.1, 1, 10, 100)) + "   mM NaCl")
for pH in (5, 6, 7, 8, 9):
    row = [solve_surface(c, pH, P_NAT)[0] * -KT for c in (1e-4, 1e-3, 0.01, 0.1, 1, 10, 100)]
    say(f"psi0 pH{pH}:" + "".join(f"{v:9.1f}" for v in row) + "   mV (surface potential, no PFAS)")
say("Native charge at pH 7 (C/m2):  " + ", ".join(f"{c:g} mM {sigma_native(solve_surface(c, 7, P_NAT)[0], 7, P_NAT):.4f}" for c in (1, 10, 100)))

# ------------------------------------------------------------------ 2. transport data and models
say()
say("=" * 92)
say("2. ALL PICTURES FITTED TO THE SAME SIX TRANSPORT POINTS (PFOA, pH 7)")
say("=" * 92)
DATA = [(1.0, 10.0, 0.0021, 0.05, "Lyu18 1 mg/L 10 mM"), (0.1, 10.0, 0.0027, 0.05, "Lyu18 0.1 mg/L 10 mM"),
        (0.01, 10.0, 0.0040, 0.05, "Lyu18 0.01 mg/L 10mM"), (1.0, 1.0, 0.0021 * 0.08 / 0.56, 0.30, "LB20 1 mg/L 1 mM"),
        (1.0, 5.0, 0.0021 * 0.23 / 0.56, 0.10, "LB20 1 mg/L 5 mM"), (1.0, 100.0, 0.0021 * 0.84 / 0.56, 0.05, "LB20 1 mg/L 100 mM")]
CO2 = 2.5e-3


def davies_f(I_M, z=1):
    s = np.sqrt(I_M)
    return 10 ** (-0.5 * z * z * (s / (1 + s) - 0.2 * I_M))


def K_le(cmg, nacl_mM, Kle, alpha, Gmax=2.39e-6, z_pfas=-1):
    """Le 2021 Eq. 5/8. Returns K_iw in cm. [S],[C] in mol/L."""
    S = cmg / MW / 1000
    Cc = nacl_mM / 1000 + S
    I = nacl_mM / 1000 + S
    f = davies_f(I)
    x = Kle * f * S * (f * Cc) ** alpha
    return Gmax * Kle * (f * Cc) ** alpha / (1 + x) * 1e3 * 100 / 1000   # (mol/m2)/(mol/L) = 1e-3 m -> cm


# check units: Gmax[mol/m2]*K*(...)[L/mol] -> m2^-1 L = 1e-3 m ; *100 -> cm
def K_le_cm(cmg, na, Kle, a):
    S = cmg / MW / 1000
    f = davies_f(na / 1000 + S)
    Cc = na / 1000 + S
    G = 2.39e-6 * Kle * S * (f * Cc) ** a / (1 + Kle * f * S * (f * Cc) ** a)
    return G / S * 1e-3 * 100


def K_phys(cmg, na, K0, mode, pH=7.0, sigma0=0.0):
    C = cmg / MW
    if mode == "A":
        phi, g = solve_surface(na + CO2, pH, None, C, K0)
    elif mode == "CR":
        phi, g = solve_surface(na + CO2, pH, P_NAT, C, K0)
    elif mode == "M2":
        phi, g = solve_surface(na + CO2, pH, None, C, K0, sigma0=sigma0)
    elif mode == "CZ":
        z = zeta_interp(7, na / 1000)
        s0 = gc(na) * np.sinh(abs(z) / KT / 2)
        phi, g = solve_surface(na + CO2, pH, None, C, K0, sigma0=s0)
    return g / C * 100


def zeta_interp(pH, c_M):
    rows = np.array(CREUX[pH]); x, y = np.log10(rows[:, 0]), rows[:, 1]
    lc = np.log10(c_M)
    if lc > x[-1]:
        return min(0.0, y[-1] + (y[-1] - y[-2]) / (x[-1] - x[-2]) * (lc - x[-1]))
    return float(np.interp(lc, x, y))


def chi2_of(pred):
    return sum(((np.log10(p) - np.log10(k)) / sd) ** 2 for p, (c, s, k, sd, _) in zip(pred, DATA))


n = len(DATA)
aicc = lambda c2, k: c2 + 2 * k + 2 * k * (k + 1) / (n - k - 1)
MODELS = {}


def fit1(fun, lo, hi):
    r = minimize_scalar(lambda lk: chi2_of([fun(c, s, 10 ** lk) for c, s, *_ in DATA]), bounds=(lo, hi), method="bounded")
    return 10 ** r.x, r.fun


K0A, cA = fit1(lambda c, s, k: K_phys(c, s, k, "A"), -6, -2); MODELS["A  self-charging"] = (1, cA, f"K0 = {K0A*100:.4f} cm")
K0Z, cZ = fit1(lambda c, s, k: K_phys(c, s, k, "CZ"), -6, -2); MODELS["CZ native = bubble zeta (old MZ)"] = (1, cZ, f"K0 = {K0Z*100:.4f} cm")
K0R, cR = fit1(lambda c, s, k: K_phys(c, s, k, "CR"), -6, -1); MODELS["CR native, charge-regulated"] = (1, cR, f"K0 = {K0R*100:.4f} cm")
c_B0 = chi2_of([K_le_cm(c, s, 221200, 0.654) for c, s, *_ in DATA]); MODELS["B0 Le 2021, published, no fit"] = (0, c_B0, "K 221,200, a 0.654")
KB1, cB1 = fit1(lambda c, s, k: K_le_cm(c, s, k, 0.654), 3, 7); MODELS["B1 Le 2021, K refitted"] = (1, cB1, f"K {KB1:,.0f}, a 0.654")
rB2 = minimize(lambda x: chi2_of([K_le_cm(c, s, 10 ** x[0], x[1]) for c, s, *_ in DATA]), [np.log10(KB1), 0.654],
               method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-6, maxiter=4000))
KB2, aB2 = 10 ** rB2.x[0], rB2.x[1]; MODELS["B2 Le 2021, K and alpha refitted"] = (2, rB2.fun, f"K {KB2:,.0f}, a {aB2:.3f}")
rM2 = minimize(lambda x: chi2_of([K_phys(c, s, 10 ** x[0], "M2", sigma0=10 ** x[1]) for c, s, *_ in DATA]), [-4.2, -2.4],
               method="Nelder-Mead"); MODELS["M2 fitted fixed native charge"] = (2, rM2.fun, f"K0 {10**rM2.x[0]*100:.4f} cm, s0 {10**rM2.x[1]:.4f} C/m2")
say(f"{'model':38s}{'k':>3s}{'chi2':>8s}{'AICc':>8s}   parameters")
for name, (k, c2, txt) in sorted(MODELS.items(), key=lambda kv: aicc(kv[1][1], max(kv[1][0], 0)) if kv[1][0] > 0 else kv[1][1]):
    a = aicc(c2, k) if k > 0 else c2
    say(f"{name:38s}{k:3d}{c2:8.2f}{a:8.2f}   {txt}")
say("(AICc for k = 0 equals chi2. Lower is better; differences below 2 are not meaningful.)")
say()
preds = {
    "A": [K_phys(c, s, K0A, "A") for c, s, *_ in DATA],
    "B0": [K_le_cm(c, s, 221200, 0.654) for c, s, *_ in DATA],
    "B2": [K_le_cm(c, s, KB2, aB2) for c, s, *_ in DATA],
    "CZ": [K_phys(c, s, K0Z, "CZ") for c, s, *_ in DATA],
    "CR": [K_phys(c, s, K0R, "CR") for c, s, *_ in DATA],
}
say(f"{'point':22s}{'observed':>9s}" + "".join(f"{k:>9s}" for k in preds))
for i, d in enumerate(DATA):
    say(f"{d[4]:22s}{d[2]:9.5f}" + "".join(f"{preds[k][i]:9.5f}" for k in preds))
say("Ratios that separate the pictures:")
for k, p in preds.items():
    say(f"   {k:3s}: K(0.01 mg/L)/K(1 mg/L) at 10 mM = {p[2]/p[0]:.2f} (obs {0.0040/0.0021:.2f});"
        f"  K(10 mM)/K(1 mM) at 1 mg/L = {p[0]/p[3]:.2f} (obs {0.0021/DATA[3][2]:.1f});  K(100)/K(10) = {p[5]/p[0]:.2f} (obs 1.50)")

# ------------------------------------------------------------------ 3. out-of-sample pH test
say()
say("=" * 92)
say("3. OUT-OF-SAMPLE TEST: pH SERIES (Lyu & Brusseau 2020), 10 mM NaCl, 1 mg/L PFOA -- NOT USED IN ANY FIT")
say("=" * 92)
PH = [(5, 0.63, 0.74), (6, 0.47, 0.78), (7, 0.48, 0.76), (8, 0.42, 0.77)]
kobs = {pH: aw * sw / (1 - sw) for pH, aw, sw in PH}
kraw = {pH: aw for pH, aw, sw in PH}
say("Observed K relative to pH 7 (corrected for saturation with A_i = (1 - Sw) A_max; raw AWIA ratio in brackets):")
say("   " + ",  ".join(f"pH {pH}: {kobs[pH]/kobs[7]:.2f} [{kraw[pH]/kraw[7]:.2f}]" for pH, *_ in PH))
rel = {}
rel["A"] = {pH: 1.0 for pH, *_ in PH}
rel["B"] = {pH: 1.0 for pH, *_ in PH}
kcr = {pH: K_phys(1.0, 10.0, K0R, "CR", pH=pH) for pH, *_ in PH}
rel["CR"] = {pH: kcr[pH] / kcr[7] for pH in kcr}


def cz_ph(pH):
    if pH in CREUX:
        return zeta_interp(pH, 0.01)
    lo, hi = (5, 7) if pH < 7 else (7, 9)
    w = (pH - lo) / (hi - lo)
    return (1 - w) * zeta_interp(lo, 0.01) + w * zeta_interp(hi, 0.01)


kcz = {}
for pH, *_ in PH:
    z = cz_ph(pH); s0 = gc(10.0) * np.sinh(abs(z) / KT / 2)
    phi, g = solve_surface(10.0 + CO2, pH, None, 1.0 / MW, K0Z, sigma0=s0)
    kcz[pH] = g
rel["CZ"] = {pH: kcz[pH] / kcz[7] for pH in kcz}
say(f"{'picture':8s}" + "".join(f"{'pH '+str(pH):>9s}" for pH, *_ in PH) + f"{'chi2 (sd 0.06 log)':>22s}")
say(f"{'observed':8s}" + "".join(f"{kobs[pH]/kobs[7]:9.2f}" for pH, *_ in PH))
for k, r in rel.items():
    c2 = sum(((np.log10(r[pH]) - np.log10(kobs[pH] / kobs[7])) / 0.06) ** 2 for pH, *_ in PH if pH != 7)
    say(f"{k:8s}" + "".join(f"{r[pH]:9.2f}" for pH, *_ in PH) + f"{c2:22.1f}")
say("A and B predict no pH effect between pH 5 and 8: PFOA is fully dissociated (Le 2021 state pKa 0-3) and")
say("[H+] at pH 5 is 0.1% of the Na+ at 10 mM, so proton pairing in B is negligible.")
say("Caveats: Kd for solid sorption was measured at pH 7 only; solid sorption at pH 5 may differ. The pH 6 point is")
say("out of order in the data (below pH 7 raw, above it after correction). Four points, one laboratory.")

# ------------------------------------------------------------------ 4. predictions for the deciding experiment
say()
say("=" * 92)
say("4. PREDICTIONS FOR THE DECIDING EXPERIMENT (1 ug/L, no co-surfactant), K relative to 1 mM NaCl, pH 7")
say("=" * 92)
SALTS = [0.1, 1.0, 10.0, 100.0]
C1 = 1e-3 / MW                                   # 1 ug/L in mol/m3


def pred_shape(picture, solute, salt, pH=7.0):
    """Relative K (arbitrary scale) for picture A/B/C at trace level."""
    z = {"anion": -1, "cation": +1, "neutral": 0}[solute]
    if picture == "A":
        return 1.0
    if picture == "B":
        if z == 0:
            return 1.0
        S = 1e-3 / MW / 1000; f = davies_f(salt / 1000 + S)
        return (f * (salt / 1000 + S)) ** aB2_use
    if picture == "C":
        phi, _ = solve_surface(salt + CO2, pH, P_NAT)
        return np.exp(z * phi)


aB2_use = 0.654
say(f"(B uses alpha = {aB2_use}; for cationic PFAS B assumes pairing with Cl- with the same alpha -- Le et al. say the")
say(" model applies to cationic surfactants but did not test it. C uses the charge-regulated native interface CR.)")
say(f"{'':10s}{'solute':9s}" + "".join(f"{s:>9g}" for s in SALTS) + "   mM NaCl")
TABLE = {}
for pic in ("A", "B", "C"):
    for sol in ("anion", "cation", "neutral"):
        v = np.array([pred_shape(pic, sol, s) for s in SALTS]); v = v / v[1]
        TABLE[(pic, sol)] = v
        say(f"{pic:10s}{sol:9s}" + "".join(f"{x:9.2f}" for x in v))
say("pH arm at 1 mM NaCl (anion, relative to pH 7):  " +
    ", ".join(f"pH {pH}: A 1.00 / B 1.00 / C {pred_shape('C','anion',1.0,pH)/pred_shape('C','anion',1.0,7):.2f}" for pH in (5, 9)))
z1 = {"LiCl": -22, "NaCl": -38, "CsCl": -45}
say("Cation-identity arm at 1 mM, pH 7 (from Creux Fig. 4 zeta, anion relative to NaCl): " +
    ", ".join(f"{k} {np.exp((v - z1['NaCl'])/KT):.2f}" for k, v in z1.items()) + "  (A and B: about 1.0)")

# ------------------------------------------------------------------ 5. power analysis
say()
say("=" * 92)
say("5. HOW MANY REPLICATES ARE NEEDED TO TELL A, B AND C APART? (Monte Carlo, 4000 runs per cell)")
say("=" * 92)
say("Design: anion, cation and neutral PFAS at 1 ug/L; NaCl 0.1, 1, 10, 100 mM; n replicates per condition;")
say("log-normal measurement error with SD s (log10 units). Each solute's absolute K is a free nuisance parameter,")
say("so only the salt dependence is used. Decision: the picture with the smallest sum of squared residuals.")


def classify(y):                     # y[sol][salt_index, rep] in log10
    scores = {}
    for pic in ("A", "B", "C"):
        ssr = 0.0
        for sol in ("anion", "cation", "neutral"):
            m = np.log10(TABLE[(pic, sol)])
            r = y[sol] - m[:, None]
            ssr += np.sum((r - r.mean()) ** 2)
        scores[pic] = ssr
    return min(scores, key=scores.get)


res_power = {}
say(f"{'s (log10)':>10s}{'n':>4s}" + "".join(f"{'truth '+p:>12s}" for p in ("A", "B", "C")) + "   (fraction correctly identified)")
for s in (0.05, 0.10, 0.15, 0.20, 0.30):
    for nrep in (1, 2, 3, 5):
        row = []
        for truth in ("A", "B", "C"):
            ok = 0
            for _ in range(4000):
                y = {sol: np.log10(TABLE[(truth, sol)])[:, None] + rng.normal(0, s, (len(SALTS), nrep)) for sol in ("anion", "cation", "neutral")}
                ok += classify(y) == truth
            row.append(ok / 4000)
        res_power[(s, nrep)] = row
        say(f"{s:10.2f}{nrep:4d}" + "".join(f"{v:12.3f}" for v in row))
say("Reference: Buckley 2023 trace-level foam data scatter about 0.1-0.2 log units around their fitted lines;")
say("Schaefer 2019 report about 25% (0.1 log) agreement for film measurements.")

# ------------------------------------------------------------------ figures
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
cc = np.logspace(-4, 2.3, 60)
for pH, col in ((5, "C2"), (7, "C0"), (9, "C3")):
    rows = np.array(CREUX[pH])
    ax[0].semilogx(rows[:, 0] * 1000, rows[:, 1], "o", color=col, label=f"Creux 2007, pH {pH}")
    ax[0].semilogx(cc, [zeta_model(P_NAT, D_SHEAR, pH, c) for c in cc], "-", color=col)
ax[0].set_xlabel("NaCl (mM)"); ax[0].set_ylabel("bubble zeta potential (mV)"); ax[0].legend(fontsize=7)
ax[0].set_title("Native interface: one 3-site-parameter model, all pH")
sg = np.logspace(-0.3, 2.2, 40)
for key, col, lab in (("A", "C3", "A self-charging"), ("CR", "C0", "C charge-regulated")):
    ax[1].loglog(sg, [K_phys(1.0, s, K0A if key == "A" else K0R, key) for s in sg], color=col, label=lab)
ax[1].loglog(sg, [K_le_cm(1.0, s, KB2, aB2) for s in sg], color="C1", label="B Le 2021 (refitted)")
ax[1].loglog(sg, [K_le_cm(1.0, s, 221200, 0.654) for s in sg], color="C1", ls=":", label="B Le 2021 (published)")
idx = [3, 4, 0, 5]
ax[1].errorbar([DATA[i][1] for i in idx], [DATA[i][2] for i in idx],
               yerr=[[DATA[i][2] * (1 - 10 ** -DATA[i][3]) for i in idx], [DATA[i][2] * (10 ** DATA[i][3] - 1) for i in idx]], fmt="ks")
ax[1].set_xlabel("NaCl (mM), PFOA 1 mg/L"); ax[1].set_ylabel("K_i (cm)"); ax[1].legend(fontsize=7); ax[1].set_title("Fit data: salt dependence")
phs = [5, 6, 7, 8]
ax[2].plot(phs, [kobs[p] / kobs[7] for p in phs], "ks", label="observed (Sw-corrected)")
ax[2].plot(phs, [kraw[p] / kraw[7] for p in phs], "k^", mfc="none", label="observed (raw AWIA)")
ax[2].plot(phs, [rel["CR"][p] for p in phs], "C0-o", label="C charge-regulated (prediction)")
ax[2].plot(phs, [1] * 4, "C3--", label="A and B (prediction)")
ax[2].set_xlabel("pH"); ax[2].set_ylabel("K relative to pH 7"); ax[2].legend(fontsize=7); ax[2].set_title("Out-of-sample: pH series")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig8_model_freeze.png"), dpi=150)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for sol, ls in (("anion", "-"), ("cation", "--"), ("neutral", ":")):
    for pic, col in (("A", "C3"), ("B", "C1"), ("C", "C0")):
        ax[0].semilogx(SALTS, TABLE[(pic, sol)], ls, color=col, marker="o", label=f"{pic} {sol}")
ax[0].set_xlabel("NaCl (mM)"); ax[0].set_ylabel("K relative to 1 mM"); ax[0].set_yscale("log"); ax[0].legend(fontsize=6, ncol=3)
ax[0].set_title("Deciding experiment: predicted patterns at 1 ug/L")
for s, col in ((0.1, "C0"), (0.2, "C1"), (0.3, "C3")):
    ax[1].plot([1, 2, 3, 5], [min(res_power[(s, n_)]) for n_ in (1, 2, 3, 5)], "o-", color=col, label=f"s = {s} log")
ax[1].axhline(0.95, color="grey", lw=0.6); ax[1].set_xlabel("replicates per condition"); ax[1].set_ylabel("worst-case correct identification")
ax[1].legend(fontsize=7); ax[1].set_title("Power of the design")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig9_power.png"), dpi=150)
open(os.path.join(HERE, "results_model_freeze.txt"), "w", encoding="utf-8").write("\n".join(OUT))

# ------------------------------------------------------------------ 6. sensitivity: salt series only
say()
say("=" * 92)
say("6. SENSITIVITY: REFIT ON THE FOUR SALT-SERIES POINTS ONLY (1 mg/L; drops the concentration series,")
say("   whose rise Brusseau et al. 2021 attribute to nonlinear solid-phase sorption rather than the interface)")
say("=" * 92)
SALT_ONLY = [DATA[i] for i in (0, 3, 4, 5)]


def chi2_sub(pred):
    return sum(((np.log10(p) - np.log10(k)) / sd) ** 2 for p, (c, s, k, sd, _) in zip(pred, SALT_ONLY))


def fit1s(fun, lo, hi):
    r = minimize_scalar(lambda lk: chi2_sub([fun(c, s, 10 ** lk) for c, s, *_ in SALT_ONLY]), bounds=(lo, hi), method="bounded")
    return 10 ** r.x, r.fun


n4 = 4
aicc4 = lambda c2, k: c2 + 2 * k + 2 * k * (k + 1) / (n4 - k - 1)
rows = []
for name, fun, lo, hi in (("A  self-charging", lambda c, s, k: K_phys(c, s, k, "A"), -6, -2),
                          ("CZ native = bubble zeta", lambda c, s, k: K_phys(c, s, k, "CZ"), -6, -2),
                          ("CR native, charge-regulated", lambda c, s, k: K_phys(c, s, k, "CR"), -6, -1),
                          ("B1 Le 2021, K refitted", lambda c, s, k: K_le_cm(c, s, k, 0.654), 3, 7)):
    k_, c2 = fit1s(fun, lo, hi)
    rows.append((name, c2, aicc4(c2, 1)))
c0 = chi2_sub([K_le_cm(c, s, 221200, 0.654) for c, s, *_ in SALT_ONLY]); rows.append(("B0 Le 2021, published", c0, c0))
rb = minimize(lambda x: chi2_sub([K_le_cm(c, s, 10 ** x[0], x[1]) for c, s, *_ in SALT_ONLY]), [5, 0.6], method="Nelder-Mead")
rows.append((f"B2 Le 2021, K and alpha (alpha={rb.x[1]:.2f})", rb.fun, aicc4(rb.fun, 2)))
say(f"{'model':40s}{'chi2':>8s}{'AICc':>8s}")
for name, c2, a in sorted(rows, key=lambda r: r[2]):
    say(f"{name:40s}{c2:8.2f}{a:8.2f}")

# ------------------------------------------------------------------ 7. robustness of the deciding experiment
say()
say("=" * 92)
say("7. ROBUSTNESS: CAN THE EXPERIMENT IDENTIFY THE RIGHT PICTURE WHEN NO MODEL IS EXACTLY TRUE?")
say("=" * 92)


def shape_C_scaled(sol, salt, scale):
    p = P_NAT.copy(); p[0] = P_NAT[0] + np.log10(scale)
    z = {"anion": -1, "cation": 1, "neutral": 0}[sol]
    return np.exp(z * solve_surface(salt + CO2, 7.0, p)[0])


def shape_B_alpha(sol, salt, a):
    if sol == "neutral":
        return 1.0
    f = davies_f(salt / 1000)
    return (f * salt / 1000) ** a


def make_truth(kind):
    t = {}
    for sol in ("anion", "cation", "neutral"):
        if kind == "C, native charge x0.5":
            v = [shape_C_scaled(sol, s, 0.5) for s in SALTS]
        elif kind == "C, native charge x2":
            v = [shape_C_scaled(sol, s, 2.0) for s in SALTS]
        elif kind == "B, alpha 0.3":
            v = [shape_B_alpha(sol, s, 0.3) for s in SALTS]
        elif kind == "B, cation unaffected by salt":
            v = [1.0 if sol == "cation" else shape_B_alpha(sol, s, 0.654) for s in SALTS]
        elif kind == "A + salting-out (k_s 0.3 /M, all solutes)":
            v = [10 ** (0.3 * s / 1000) for s in SALTS]
        v = np.array(v); t[sol] = v / v[1]
    return t


expect = {"C, native charge x0.5": "C", "C, native charge x2": "C", "B, alpha 0.3": "B",
          "B, cation unaffected by salt": "B", "A + salting-out (k_s 0.3 /M, all solutes)": "A"}


def classify_sub(y, sols, idx):
    sc = {}
    for pic in ("A", "B", "C"):
        ssr = 0.0
        for sol in sols:
            m = np.log10(TABLE[(pic, sol)])[idx]
            r = y[sol] - m[:, None]
            ssr += np.sum((r - r.mean()) ** 2)
        sc[pic] = ssr
    return min(sc, key=sc.get)


designs = {"full: 3 solutes x 4 salts": (("anion", "cation", "neutral"), [0, 1, 2, 3]),
           "lean: anion + cation x (1, 10 mM)": (("anion", "cation"), [1, 2])}
say("Fraction of 3000 simulated experiments assigned to the intended picture (n = 3 replicates):")
say(f"{'true behaviour':44s}{'intended':>9s}" + "".join(f"{'s=' + str(s) + ' ' + d.split(':')[0]:>16s}" for d in designs for s in (0.15, 0.25)))
for kind, want in expect.items():
    t = make_truth(kind)
    out = []
    for dname, (sols, idx) in designs.items():
        for s in (0.15, 0.25):
            ok = 0
            for _ in range(3000):
                y = {sol: np.log10(t[sol][idx])[:, None] + rng.normal(0, s, (len(idx), 3)) for sol in sols}
                ok += classify_sub(y, sols, idx) == want
            out.append(ok / 3000)
    say(f"{kind:44s}{want:>9s}" + "".join(f"{v:16.3f}" for v in out))
say("Predicted shapes of the perturbed truths (anion and cation, 0.1/1/10/100 mM, relative to 1 mM):")
for kind in expect:
    t = make_truth(kind)
    say(f"   {kind:44s} anion " + " ".join(f"{x:.2f}" for x in t["anion"]) + " | cation " + " ".join(f"{x:.2f}" for x in t["cation"]))
open(os.path.join(HERE, "results_model_freeze.txt"), "w", encoding="utf-8").write("\n".join(OUT))

# ------------------------------------------------------------------ 8. flexible pictures: robust decision rule
say()
say("=" * 92)
say("8. DECISION RULE WITH FLEXIBLE PICTURES (each picture may adjust within its own physics)")
say("=" * 92)
say("A: no salt dependence (0 shape parameters).  B: K ~ (f c)^a, with separate a_anion, a_cation in [0, 1]")
say("(2 parameters; covers 'cation unaffected').  C: native charge scaled by a free factor 0.1-10 (1 parameter).")
say("Every solute keeps a free absolute level. Score: chi2 + 2k (AIC with known noise s). Same simulated truths as section 7.")
SC = np.logspace(-1, 1, 41)
CGRID = {sol: np.array([[shape_C_scaled(sol, s, sc) for s in SALTS] for sc in SC]) for sol in ("anion", "cation")}
for sol in CGRID:
    CGRID[sol] = np.log10(CGRID[sol] / CGRID[sol][:, [1]])
AL = np.linspace(0, 1, 41)
BGRID = np.log10(np.array([[shape_B_alpha("anion", s, a) for s in SALTS] for a in AL]))
BGRID = BGRID - BGRID[:, [1]]


def ssr_fixed(y, sols, idx, shapes):
    tot = 0.0
    for sol in sols:
        r = y[sol] - shapes[sol][idx][:, None]
        tot += np.sum((r - r.mean()) ** 2)
    return tot


def ssr_grid(yv, grid, idx):
    """yv: (len(idx), n) for one solute; grid: (G, len(SALTS)) log shapes. Return min SSR over grid."""
    g = grid[:, idx]
    r = yv[None, :, :] - g[:, :, None]
    r = r - r.mean(axis=(1, 2), keepdims=True)
    return np.min(np.sum(r ** 2, axis=(1, 2)))


def classify_flex(y, sols, idx, s):
    zero = {sol: np.zeros(len(SALTS)) for sol in sols}
    neut = y.get("neutral")
    sA = ssr_fixed(y, sols, idx, zero)
    # B: independent best alpha per charged solute; neutral flat
    sB = sum(ssr_grid(y[sol], BGRID, idx) for sol in sols if sol != "neutral")
    sB += ssr_fixed({"neutral": neut}, ["neutral"], idx, zero) if neut is not None else 0.0
    kB = sum(1 for sol in sols if sol != "neutral")
    # C: one shared native-charge scale
    best = np.inf
    for j in range(len(SC)):
        t = 0.0
        for sol in sols:
            if sol == "neutral":
                t += ssr_fixed({"neutral": neut}, ["neutral"], idx, zero)
            else:
                g = CGRID[sol][j][idx]
                r = y[sol] - g[:, None]; t += np.sum((r - r.mean()) ** 2)
        best = min(best, t)
    sC = best
    score = {"A": sA / s**2, "B": sB / s**2 + 2 * kB, "C": sC / s**2 + 2}
    return min(score, key=score.get)


truths = dict(expect)
truths.update({"A exact": "A", "B exact (Le, alpha 0.654)": "B", "C exact (charge-regulated)": "C"})


def truth_shapes(kind):
    if kind == "A exact":
        return {sol: np.ones(len(SALTS)) for sol in ("anion", "cation", "neutral")}
    if kind.startswith("B exact"):
        return {sol: TABLE[("B", sol)] for sol in ("anion", "cation", "neutral")}
    if kind.startswith("C exact"):
        return {sol: TABLE[("C", sol)] for sol in ("anion", "cation", "neutral")}
    return make_truth(kind)


say(f"{'true behaviour':44s}{'intended':>9s}" + "".join(f"{'s=' + str(s) + ' ' + d.split(':')[0]:>16s}" for d in designs for s in (0.15, 0.25)))
for kind, want in truths.items():
    t = truth_shapes(kind)
    out = []
    for dname, (sols, idx) in designs.items():
        for s in (0.15, 0.25):
            ok = 0
            for _ in range(1500):
                y = {sol: np.log10(t[sol][idx])[:, None] + rng.normal(0, s, (len(idx), 3)) for sol in sols}
                ok += classify_flex(y, sols, idx, s) == want
            out.append(ok / 1500)
    say(f"{kind:44s}{want:>9s}" + "".join(f"{v:16.3f}" for v in out))
say("(n = 3 replicates per condition; 1500 simulations per cell.)")
open(os.path.join(HERE, "results_model_freeze.txt"), "w", encoding="utf-8").write("\n".join(OUT))
