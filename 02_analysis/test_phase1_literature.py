"""
Phase-1 literature tests. Uses numbers taken from the PDFs in 01_literature/pdf.

T1  Zero-extra-parameter test of the native-charge idea:
    take the bubble zeta potential measured by Creux et al. 2007 (J. Phys. Chem. C 111, 3753, Fig. 4,
    NaCl, initial pH 7; values READ FROM THE FIGURE, +-3 mV) as the potential of the PFAS-free
    interface, and fit only K0 to the six transport-measured PFOA coefficients
    (Lyu 2018; Lyu & Brusseau 2020). Compare with M1 (no native charge, also one parameter).
T2  Is the native charge fitted from PFAS data (M2) the same as the charge implied by the zeta potential?
T3  Buckley et al. 2023 (Water Res. 239, 120028): trace PFOA/PFHxS with SDS co-surfactant.
    k' READ FROM FIG. 5 (dashed lines): PFOA 1.4e-4 m (0.01 M), 7e-4 m (0.1 M);
    PFHxS 5e-5 m (0.01 M), 4e-4 m (0.1 M).  Does an SDS-set potential explain the salt ratio?
T4  What the three published/candidate pictures predict for the trace-level salt and sign test.
T5  Cation series at trace level predicted from Creux Fig. 4 (LiCl, NaCl, CsCl at 1 mM).

Run: python test_phase1_literature.py -> results_phase1_tests.txt, fig7_zeta_test.png
"""
import os
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
A = 2 * EPS * R * T / F**2
GM, MW, CO2, KT = 4e-6, 414.07, 2.5e-3, 25.69
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def s_of(c):                       # sqrt(8 eps R T c), C/m2, c in mol/m3 of 1:1 salt
    return np.sqrt(8 * EPS * R * T * c)


def solve(c, nacl, K0, sigma0=0.0, extra_anion_surf=0.0):
    """Anionic trace/finite solute in NaCl. sigma0: native charge (C/m2). Returns Gamma, phi."""
    cs = nacl + c + CO2

    def gam(phi):
        x = K0 * c * np.exp(-phi)
        return x / (1 + x / GM)

    def resid(phi):
        return s_of(cs) * np.sinh(phi / 2) - (F * gam(phi) + sigma0 + extra_anion_surf)
    phi = brentq(resid, 0.0, 45.0, xtol=1e-14, rtol=1e-12)
    return gam(phi), phi


# ---- Creux et al. 2007, Fig. 4, NaCl (diamonds), initial pH 7: (mol/L, mV), read from figure
creux = np.array([(1e-6, -63), (1e-5, -59), (1e-4, -48), (3e-4, -44), (1e-3, -38), (5e-3, -25), (3e-2, -14)])


def zeta(c_M):
    lc = np.log10(c_M)
    x, y = np.log10(creux[:, 0]), creux[:, 1]
    if lc > x[-1]:                 # extrapolate with the last slope, capped at 0
        return min(0.0, y[-1] + (y[-1] - y[-2]) / (x[-1] - x[-2]) * (lc - x[-1]))
    return float(np.interp(lc, x, y))


def sigma_from_zeta(c_mM):
    return s_of(c_mM) * np.sinh(abs(zeta(c_mM / 1000.0)) / KT / 2)


data = [(1.0, 10.0, 0.0021, 0.05), (0.1, 10.0, 0.0027, 0.05), (0.01, 10.0, 0.0040, 0.05),
        (1.0, 1.0, 0.0021 * 0.08 / 0.56, 0.30), (1.0, 5.0, 0.0021 * 0.23 / 0.56, 0.10),
        (1.0, 100.0, 0.0021 * 0.84 / 0.56, 0.05)]
labels = ["1 mg/L,10mM", "0.1 mg/L,10mM", "0.01mg/L,10mM", "1 mg/L,1mM", "1 mg/L,5mM", "1 mg/L,100mM"]


def K_cm(cmg, na, K0, mode, scale=1.0):
    c = cmg / MW
    s0 = scale * sigma_from_zeta(na) if mode == "zeta" else (mode if isinstance(mode, float) else 0.0)
    return solve(c, na, K0, sigma0=s0)[0] / c * 100


def chi2(K0, mode, scale=1.0):
    return sum(((np.log10(K_cm(c, s, K0, mode, scale)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in data)


def fit(mode, scale=1.0):
    r = minimize_scalar(lambda lk: chi2(10 ** lk, mode, scale), bounds=(-6, -2), method="bounded")
    return 10 ** r.x, r.fun


say("=" * 86)
say("T1. ZETA-POTENTIAL MODEL WITH NO EXTRA FITTED PARAMETER")
say("=" * 86)
say("Bubble zeta potential, NaCl, pH 7 (Creux 2007 Fig. 4, read from figure):")
say("   " + "   ".join(f"{c*1000:g} mM: {z:.0f} mV" for c, z in creux))
say(f"   interpolated / extrapolated: 1 mM {zeta(1e-3):.0f}, 5 mM {zeta(5e-3):.0f}, 10 mM {zeta(1e-2):.0f}, 100 mM {zeta(0.1):.0f} mV")
say()
n = len(data)
aicc = lambda c2, k: c2 + 2 * k + 2 * k * (k + 1) / (n - k - 1)
K1, c1 = fit("none")
Kz, cz = fit("zeta")
say(f"{'model':46s}{'k':>3s}{'K0 (cm)':>10s}{'chi2':>8s}{'AICc':>8s}")
say(f"{'M1 self-charging only':46s}{1:3d}{K1*100:10.4f}{c1:8.2f}{aicc(c1,1):8.2f}")
say(f"{'MZ self-charging + native potential = zeta':46s}{1:3d}{Kz*100:10.4f}{cz:8.2f}{aicc(cz,1):8.2f}")
say(f"   (earlier fit: M2 with a fitted fixed native charge, k = 2: chi2 10.98, AICc 18.98)")
say(f"Delta AICc (M1 - MZ) = {aicc(c1,1)-aicc(cz,1):.2f} with the SAME number of fitted parameters.")
say()
say(f"{'point':16s}{'observed':>10s}{'M1':>10s}{'MZ':>10s}")
for (c, s, k, sd), lab in zip(data, labels):
    say(f"{lab:16s}{k:10.5f}{K_cm(c, s, K1, 'none'):10.5f}{K_cm(c, s, Kz, 'zeta'):10.5f}")
say()
say("Sensitivity of MZ to the zeta reading (all zeta-derived charges scaled):")
for sc in (0.5, 0.75, 1.0, 1.25, 1.5, 2.0):
    k, c2 = fit("zeta", sc)
    say(f"   charge x{sc:4.2f}:  K0 = {k*100:.4f} cm, chi2 = {c2:6.2f}, AICc = {aicc(c2,1):6.2f}")
say("Note: a zeta potential is measured at the shear plane and is normally SMALLER than the surface")
say("potential, so scale factors above 1 are the physically expected direction.")

say()
say("=" * 86)
say("T2. NATIVE CHARGE: FITTED FROM PFAS DATA versus IMPLIED BY THE ZETA POTENTIAL")
say("=" * 86)
say("Charge fitted to PFOA transport data alone (M2, fit_transport_set.py): 0.0037 C/m2")
say("Diffuse-layer charge implied by Creux's zeta potential, sigma = sqrt(8 eps R T c) sinh(e zeta / 2kT):")
for c in (1.0, 5.0, 10.0, 30.0, 100.0):
    say(f"   {c:6.0f} mM NaCl: zeta {zeta(c/1000):5.0f} mV -> {sigma_from_zeta(c):.4f} C/m2")
say("Potentials: M2 fit gives -45, -16, -5 mV at 1, 10, 100 mM; zeta gives "
    f"{zeta(1e-3):.0f}, {zeta(1e-2):.0f}, {zeta(0.1):.0f} mV.")
say("Two independent routes (PFAS column transport; bubble electrophoresis) give the same charge within a factor ~1.5.")

say()
say("=" * 86)
say("T3. BUCKLEY 2023: TRACE PFAS WITH SDS CO-SURFACTANT")
say("=" * 86)
obs = {"PFOA": (1.4e-4, 7e-4), "PFHxS": (5e-5, 4e-4)}       # k' in m at 0.01 and 0.1 M NaCl (read from Fig. 5)
say("Observed k' (cm), read from Fig. 5:  PFOA 0.014 -> 0.070 (x5.0);  PFHxS 0.005 -> 0.040 (x8.0), for 0.01 -> 0.1 M NaCl,")
say("at 0.05-90 ug/L PFAS where isotherms were linear. SDS at steady state: 6.1 mg/L (0.01 M) and 3.0 mg/L (0.1 M).")
say("Model: SDS charges the interface; trace PFAS feel that potential: k' = K0 * exp(-phi).")
say("SDS K0 is not known independently. Brusseau 2019 Table 1 lists SDS K_i = 2.36e-4 cm in DI water,")
say("the same as PFOA (2.32e-4 cm), so K0(SDS) ~ K0(PFOA) is used as a first estimate, with a x3 sensitivity band.")
MW_SDS = 288.4
say(f"{'K0(SDS) cm':>12s}{'native charge':>15s}{'phi 0.01M':>11s}{'phi 0.1M':>10s}{'predicted ratio k(0.1M)/k(0.01M)':>36s}")
for K0s in (0.0013, 0.004, 0.012):
    for native in (False, True):
        ph = []
        for na, mg in ((10.0, 6.1), (100.0, 3.0)):
            c = mg / MW_SDS
            s0 = sigma_from_zeta(na) if native else 0.0
            ph.append(solve(c, na, K0s / 100, sigma0=s0)[1])
        say(f"{K0s:12.4f}{'zeta (Creux)' if native else 'none':>15s}{ph[0]:11.2f}{ph[1]:10.2f}{np.exp(ph[0]-ph[1]):36.2f}")
say("Predictions of other pictures for the same ratio:")
say("   self-charging by PFAS alone (no SDS effect, no native charge): 1.00")
al = 0.67; fa = lambda I: 10 ** (-0.5 * (np.sqrt(I) / (1 + np.sqrt(I)) - 0.2 * I))
say(f"   Le et al. 2021 mass-action, K_iw-0 ~ (f*C)^alpha, alpha = 0.67: {((fa(0.1)*0.1)/(fa(0.01)*0.01))**al:.2f}")
say("Absolute values: Buckley's PFOA k' at 0.01 M (0.014 cm) is 3.5-4 times the transport and tension values")
say("(0.0032-0.0040 cm) although anionic SDS should lower it. The methods disagree in absolute terms; only ratios are used here.")

say()
say("=" * 86)
say("T4. WHAT EACH PICTURE PREDICTS AT TRACE LEVEL WITH NO CO-SURFACTANT (PFOA, 10 ng/L)")
say("=" * 86)
say(f"{'picture':52s}{'anion K(10mM)/K(1mM)':>22s}{'cation K(10mM)/K(1mM)':>23s}{'neutral':>9s}")
say(f"{'A. self-charging only (M1)':52s}{1.00:22.2f}{1.00:23.2f}{1.00:9.2f}")
r_le = ((fa(0.01) * 0.01) / (fa(0.001) * 0.001)) ** al
say(f"{'B. Le 2021 mass-action (counterion pairing)':52s}{r_le:22.2f}{r_le:23.2f}{1.00:9.2f}")
pz1, pz10 = abs(zeta(1e-3)) / KT, abs(zeta(1e-2)) / KT
say(f"{'C. native potential = Creux zeta':52s}{np.exp(pz1-pz10):22.2f}{np.exp(pz10-pz1):23.2f}{1.00:9.2f}")
say("B assumes the cationic PFAS pairs with its own counter-anion (Cl-) with the same alpha, as Le et al. state the")
say("model applies to cationic surfactants. Only C predicts opposite directions for anionic and cationic PFAS.")
say("Existing trace data without co-surfactant: Schaefer 2019 film experiments, PFOS, 'less than a factor of 2'")
say("between DI water, 0.001 M and 0.01 M NaCl. That is closest to A and C and below B.")

say()
say("=" * 86)
say("T5. CATION SERIES AT TRACE LEVEL (prediction from Creux Fig. 4 at 1 mM, pH 7)")
say("=" * 86)
zc = {"LiCl": -22, "NaCl": -38, "CsCl": -45}
say("Zeta at 1 mM (read from figure): " + ", ".join(f"{k} {v} mV" for k, v in zc.items()))
say("Predicted trace K_i for an anionic PFAS, relative to NaCl: " +
    ", ".join(f"{k} x{np.exp((v - zc['NaCl'])/KT):.2f}" for k, v in zc.items()))
say("Order Li > Na > Cs, the reverse of the headgroup-binding order reported at high coverage (K > Na > Li).")
say("A reversal of the cation series between trace and crowded regimes is a further test of picture C.")

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4))
sg = np.logspace(-0.3, 2.2, 50)
ax[0].loglog(sg, [K_cm(1.0, s, K1, "none") for s in sg], "C3", label="M1: self-charging only (1 parameter)")
ax[0].loglog(sg, [K_cm(1.0, s, Kz, "zeta") for s in sg], "C0", label="MZ: + native potential = bubble zeta (1 parameter)")
idx = [3, 4, 0, 5]
ax[0].errorbar([data[i][1] for i in idx], [data[i][2] for i in idx],
               yerr=[[data[i][2] * (1 - 10 ** -data[i][3]) for i in idx], [data[i][2] * (10 ** data[i][3] - 1) for i in idx]],
               fmt="ks", label="transport data (Lyu 2018; Lyu & Brusseau 2020)")
ax[0].set_xlabel("NaCl (mM), PFOA 1 mg/L"); ax[0].set_ylabel("K_i (cm)"); ax[0].legend(fontsize=7)
ax[0].set_title("PFOA adsorption against salt")
cc = np.logspace(-3, 2, 40)
ax[1].semilogx(cc, [zeta(c / 1000) for c in cc], "C0-", label="bubble zeta, Creux 2007 (interpolated)")
ax[1].plot(creux[:, 0] * 1000, creux[:, 1], "C0o")
m2 = [-KT * 2 * np.arcsinh(0.00366 / s_of(c)) for c in cc]
ax[1].semilogx(cc, m2, "C1--", label="native potential fitted to PFOA data alone (M2)")
ax[1].set_xlabel("NaCl (mM)"); ax[1].set_ylabel("potential (mV)"); ax[1].legend(fontsize=7)
ax[1].set_title("Two independent routes to the surface potential")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig7_zeta_test.png"), dpi=160)
open(os.path.join(HERE, "results_phase1_tests.txt"), "w", encoding="utf-8").write("\n".join(OUT))
