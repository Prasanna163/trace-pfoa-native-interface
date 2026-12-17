"""
Gouy-Chapman-Davies null model for ionic PFAS adsorption at the air-water interface.

Purpose: test how much of the "salt effect" reported in the literature review is
generic double-layer electrostatics with NO specific ion binding and NO fitted
salt parameter. One intrinsic parameter per molecule: K0 (Henry constant, m).

Model (anionic surfactant R-, planar interface, point-charge diffuse layer):
    Gamma = K0 * c * (1 - Gamma/Gm) * exp(-phi)          (Davies isotherm)
    (F*Gamma)^2 = 2*eps*R*T * sum_i c_i*(exp(-z_i*psi) - 1)   (Grahame)
with psi = -phi the reduced surface potential (negative surface), concentrations
in mol/m3. Units SI throughout; K printed in cm where compared with literature.

Run:  python gc_davies_model.py        (writes results.txt and figures next to it)
"""
import os
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
GM = 4.0e-6            # mol/m2, max surface excess (PFOA-like); only matters near saturation
CO2 = 2.5e-3           # mol/m3 of H+ and HCO3- in air-equilibrated "DI" water (pH 5.6)
MW_PFOA = 414.07
OUT = []


def say(s=""):
    print(s)
    OUT.append(s)


def grahame_sigma2(phi, ions):
    """ions: list of (z, c_bulk mol/m3). Surface is negative, reduced potential = -phi."""
    return 2 * EPS * R * T * sum(c * np.expm1(z * phi) for z, c in ions)


def solve(c_pfas, K0, na=0.0, ca=0.0, counter="Na", co2=True, phi0=0.0):
    """Return (Gamma, phi). na, ca are ADDED NaCl and CaCl2 (mol/m3).
    counter: counterion delivered with the PFAS salt. phi0: pre-existing reduced
    potential of the bare interface (0 = uncharged bare interface)."""
    ions = []
    cat1 = na + (c_pfas if counter == "Na" else 0.0) + (CO2 if co2 else 0.0)
    an1 = na + 2 * ca + c_pfas + (CO2 if co2 else 0.0)
    ions.append((+1, cat1))
    ions.append((-1, an1))
    if ca > 0:
        ions.append((+2, ca))

    def resid(phi):
        sig2 = grahame_sigma2(phi, ions)
        gam = np.sqrt(max(sig2, 0.0)) / F
        return gam - K0 * c_pfas * (1 - gam / GM) * np.exp(-(phi + phi0))

    phi = brentq(resid, 0.0, 40.0, xtol=1e-15, rtol=1e-12)
    gam = np.sqrt(grahame_sigma2(phi, ions)) / F
    return gam, phi, ions


def ion_excess(phi_s, ions, z_target):
    """Diffuse-layer surface excess of ion z_target (mol/m2) by integrating over potential."""
    c_t = sum(c for z, c in ions if z == z_target)
    if c_t == 0:
        return 0.0

    def integrand(p):
        s2 = sum(c * (np.exp(z * p) - 1.0) for z, c in ions)
        return c_t * (np.exp(z_target * p) - 1.0) / np.sqrt(2 * F * F / (EPS * R * T) * s2)

    val, _ = quad(integrand, 1e-9, phi_s, limit=200)
    return val


def kapp_cm(c, K0, **kw):
    g, phi, _ = solve(c, K0, **kw)
    return g / c * 100.0


# ---------------------------------------------------------------- 1. PFOA check
say("=" * 78)
say("1. ONE-PARAMETER CHECK AGAINST THE PFOA NUMBERS QUOTED IN THE REVIEW")
say("=" * 78)
c1 = 1.0 / MW_PFOA          # 1 mg/L in mol/m3
# FIX 2026-11-12: each literature value is now evaluated at the PFOA concentration it refers to.
# (Session 1 evaluated all three at 1 mg/L; the 0.0032 cm value is reported for 10 ug/L and the
#  DI value is Brusseau 2019 Table 1 at its 0.1 mg/L target concentration.)
lit = [("DI water", dict(na=0.0), 0.000232, "Brusseau 2019 Table 1, 0.1 mg/L, DI", 0.1),
       ("0.01 M NaCl", dict(na=10.0), 0.0032, "Brusseau et al. 2021 (WR 117405), 10 ug/L", 0.01),
       ("0.1 M NaCl", dict(na=100.0), 0.0082, "Lyu & Brusseau 2020, tension at 1 mg/L", 1.0)]


def misfit(logK0):
    return sum((np.log10(kapp_cm(cm / MW_PFOA, 10 ** logK0, **kw)) - np.log10(v)) ** 2 for _, kw, v, _, cm in lit)


grid = np.linspace(-5.5, -2.5, 601)
best = grid[np.argmin([misfit(g) for g in grid])]
K0_PFOA = 10 ** best
say(f"Fitted intrinsic Henry constant K0(PFOA) = {K0_PFOA*100:.4f} cm "
    f"(dG_ads ~ {-R*T*np.log(K0_PFOA/1e-9)/1000:.1f} kJ/mol for a 1 nm interfacial layer)")
say(f"{'condition':14s}{'model K_app (cm)':>18s}{'literature (cm)':>18s}{'ratio':>8s}   source")
for name, kw, v, src, cm in lit:
    k = kapp_cm(cm / MW_PFOA, K0_PFOA, **kw)
    say(f"{name:14s}{k:18.5f}{v:18.5f}{k/v:8.2f}   {src}")
say("No salt parameter was fitted. Note the misfit at both ends (see manuscript section on model adequacy).")
say("CAVEAT: the three literature values come from different methods and fitting conventions; each is")
say("evaluated at its own reported concentration. Treat as a plausibility test, not a validation.")

# ---------------------------------------------------- 2. Freundlich exponent
say()
say("=" * 78)
say("2. LOCAL FREUNDLICH EXPONENT n = dlnGamma/dlnc  (prediction: 2/3 in salt-free water)")
say("=" * 78)
cs = np.logspace(-7, 1, 400)      # mol/m3  (0.04 ug/L .. 4 g/L PFOA)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for label, kw in [("DI (CO2-equilibrated)", dict(na=0.0)), ("1 mM NaCl", dict(na=1.0)),
                  ("10 mM NaCl", dict(na=10.0)), ("100 mM NaCl", dict(na=100.0))]:
    g = np.array([solve(c, K0_PFOA, **kw)[0] for c in cs])
    n = np.gradient(np.log(g), np.log(cs))
    ax[0].loglog(cs * MW_PFOA * 1000, g / cs * 100, label=label)
    ax[1].semilogx(cs * MW_PFOA * 1000, n, label=label)
    for target in (1e-5, 1e-3, 1e-1):
        i = np.argmin(abs(cs - target))
        say(f"{label:22s} c = {cs[i]*MW_PFOA*1000:10.2f} ug/L   K_app = {g[i]/cs[i]*100:.5f} cm   n = {n[i]:.2f}")
ax[0].set_xlabel("PFOA (ug/L)"); ax[0].set_ylabel("apparent K_i = Gamma/c (cm)")
ax[0].set_title("Apparent K_i is not a constant"); ax[0].legend(fontsize=8)
ax[1].axhline(2 / 3, ls=":", c="k"); ax[1].axhline(1 / 3, ls=":", c="grey")
ax[1].set_xlabel("PFOA (ug/L)"); ax[1].set_ylabel("local Freundlich exponent n")
ax[1].set_title("n -> 1 (Henry), 2/3 (no salt), 1/3 (salt, high potential)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig1_kapp_and_freundlich.png"), dpi=160)

# ------------------------------------------------------- 3. crossover map c*
say()
say("=" * 78)
say("3. CROSSOVER CONCENTRATION c* WHERE SELF-CHARGING CUTS K_app BY 20%")
say("   Below c*, salt cannot matter through generic electrostatics.")
say("=" * 78)
species = [("PFBA-like", K0_PFOA / 300, 214.0), ("PFHxA-like", K0_PFOA / 15, 314.0),
           ("PFOA", K0_PFOA, 414.1), ("PFOS-like", K0_PFOA * 12, 500.1),
           ("PFDA-like", K0_PFOA * 20, 514.1)]
say("(K0 for species other than PFOA are ORDER-OF-MAGNITUDE placeholders to show scaling.)")
say(f"{'species':12s}{'K0 (cm)':>10s}" + "".join(f"{s:>16s}" for s in ["DI", "1 mM", "10 mM", "100 mM"]) + "   (c* in ug/L)")
fig, ax = plt.subplots(figsize=(6, 4.2))
Is = np.logspace(-2.3, 2.7, 40)
for name, K0, mw in species:
    row = []
    for na in (0.0, 1.0, 10.0, 100.0):
        f = lambda lc: solve(10 ** lc, K0, na=na)[0] / (10 ** lc * K0) - 0.8
        row.append(10 ** brentq(f, -9, 3) * mw * 1000)
    say(f"{name:12s}{K0*100:10.5f}" + "".join(f"{v:16.3g}" for v in row))
    cstar = [10 ** brentq(lambda lc: solve(10 ** lc, K0, na=na)[0] / (10 ** lc * K0) - 0.8, -9, 3) * mw * 1000 for na in Is]
    ax.loglog(Is, cstar, label=name)
ax.set_xlabel("added 1:1 salt (mM)"); ax.set_ylabel("c* (ug/L)")
ax.set_title("Regime map: Henry (below) vs self-charged (above)"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig2_regime_map.png"), dpi=160)

# ------------------------------------------------- 4. QSPR slope compression
say()
say("=" * 78)
say("4. DOES MEASURING AT A FIXED mg/L REFERENCE COMPRESS THE CHAIN-LENGTH SLOPE?")
say("=" * 78)
K0s = K0_PFOA * np.logspace(-2.5, 1.5, 9)
for label, kw in [("DI", dict(na=0.0)), ("10 mM NaCl", dict(na=10.0))]:
    for cref_mgL in (0.1, 10.0):
        c = cref_mgL / 414.0
        ka = np.array([kapp_cm(c, k, **kw) for k in K0s])
        slope = np.polyfit(np.log10(K0s), np.log10(ka), 1)[0]
        say(f"{label:11s} reference {cref_mgL:5.1f} mg/L : d log K_app / d log K0 = {slope:.2f}")
say("A slope below 1 means a QSPR trained on such values under-states the true per-CF2")
say("increment. Review-internal symptom: Brusseau slope 0.020 per cm3/mol x ~23-28 cm3 per CF2")
say("= 0.46-0.56 log units (x2.9-3.6 per CF2, -2.6 to -3.2 kJ/mol) versus Alraigi's -4.2 kJ/mol")
say("(x5.4 per CF2). The ratio 0.62-0.76 sits between the Henry limit (1) and the limit 1/3.")

# -------------------------------------------------------------- 5. calcium
say()
say("=" * 78)
say("5. CALCIUM WITH NO SPECIFIC BINDING (pure Grahame, mixed electrolyte)")
say("=" * 78)
say("5a. Matched ionic strength, PFOA 1 mg/L:  NaCl at I  versus  CaCl2 at I/3")
say(f"{'I (mM)':>8s}{'K_app Na (cm)':>16s}{'K_app Ca (cm)':>16s}{'Ca/Na':>8s}{'dlogK':>8s}")
for I in (0.3, 1.0, 3.0, 10.0, 30.0, 100.0):
    kna = kapp_cm(c1, K0_PFOA, na=I)
    kca = kapp_cm(c1, K0_PFOA, ca=I / 3.0)
    say(f"{I:8.1f}{kna:16.5f}{kca:16.5f}{kca/kna:8.2f}{np.log10(kca/kna):8.2f}")
say("-> a Ca-over-Na 'residual' appears at matched ionic strength with ZERO specific binding,")
say("   and it vanishes as c -> 0. Ionic strength is the wrong matching variable for a charged interface.")
say()
say("5b. Same comparison at 10 mM ionic strength versus PFOA concentration")
say(f"{'PFOA (ug/L)':>12s}{'K_app Na':>12s}{'K_app Ca':>12s}{'Ca/Na':>8s}")
for cmg in (1e-4, 1e-2, 1.0, 100.0):
    c = cmg / MW_PFOA
    kna = kapp_cm(c, K0_PFOA, na=10.0); kca = kapp_cm(c, K0_PFOA, ca=10.0 / 3)
    say(f"{cmg*1000:12.1f}{kna:12.5f}{kca:12.5f}{kca/kna:8.2f}")
say()
say("5c. Trace Ca2+ impurity in a 'sodium' experiment (An et al. 1996 effect) and the Gibbs prefactor")
say("    n = 2 - 2*Gamma_Ca/Gamma_R  in the no-swamping-salt limit (n=2 pure Na, n=1 fully Ca-compensated)")
say(f"{'PFOA mg/L':>10s}{'NaCl mM':>9s}{'Ca uM':>8s}{'K_app cm':>11s}{'vs Ca-free':>11s}{'charge % by Ca':>16s}{'n_Gibbs':>9s}")
for cmg in (1.0, 100.0):
    for na in (0.0, 1.0):
        for ca_uM in (0.0, 1.0, 10.0, 100.0):
            c = cmg / MW_PFOA
            g, phi, ions = solve(c, K0_PFOA, na=na, ca=ca_uM * 1e-3)
            g0 = solve(c, K0_PFOA, na=na)[0]
            gca = ion_excess(phi, ions, +2)
            frac = 2 * gca / g
            say(f"{cmg:10.0f}{na:9.1f}{ca_uM:8.0f}{g/c*100:11.5f}{g/g0:11.2f}{100*frac:16.1f}{2-frac:9.2f}")
say("-> micromolar Ca2+ (0.04-4 mg/L, i.e. ordinary glassware/reagent/tap contamination) takes over")
say("   the double layer at mg/L PFAS. A Na-vs-Ca contrast is meaningless without measured Ca in every solution,")
say("   and the Gibbs prefactor cannot be fixed 'from stoichiometry': it has to be measured (Gamma_Ca).")

# ---------------------------------------------------- 6. interface charge test
say()
say("=" * 78)
say("6. SIGN-FLIP TEST: what a pre-charged bare interface would do in the Henry regime")
say("=" * 78)
say("If the bare air-water interface carries potential psi0 (bubble zeta is reported at -20 to -65 mV")
say("in low-salt water; origin disputed), then at trace level K = K0*exp(-z*e*psi0/kT):")
for psi in (-60, -40, -20, 0):
    a = np.exp(psi / 25.69); cplus = np.exp(-psi / 25.69)
    say(f"  psi0 = {psi:4d} mV : anion x{a:5.2f}   cation x{cplus:5.2f}   zwitterion/neutral x1.00   cation/anion contrast x{cplus/a:6.1f}")
say("Salt and Ca2+ collapse psi0, so the trace-level salt effect must have OPPOSITE sign for")
say("anionic and cationic PFAS and be absent for neutral ones. No fitted parameter. Falsifiable in one week.")

# ---------------------------------------------- 7. measurement-design numbers
say()
say("=" * 78)
say("7. MEASUREMENT DESIGN NUMBERS")
say("=" * 78)
D = 5e-10
say("Diffusion-limited equilibration time tau ~ K^2/D and bulk depletion K*(A/V):")
say(f"{'K_i (cm)':>10s}{'tau':>14s}{'pendant drop r=1.5mm':>24s}{'trough depth 1 cm':>20s}")
for kcm in (0.001, 0.01, 0.1, 1.0):
    tau = (kcm / 100) ** 2 / D
    t = f"{tau:.0f} s" if tau < 3600 else f"{tau/3600:.1f} h"
    say(f"{kcm:10.3f}{t:>14s}{100*kcm*3/0.15/(1+kcm*3/0.15):23.0f}%{100*kcm*1.0/(1+kcm):19.0f}%")
say("-> for K_i > 0.05 cm (long chains with Ca2+), a pendant drop loses most of its solute to its own")
say("   surface and equilibrates over hours. 'Slow fluorotelomer desorption' (H8) must be separated from this.")
say()
say("Foam fractionation: ideal batch stripping  C/C0 = exp(-K_i * (6/d) * Vgas/Vliq)")
say(f"{'K_i (cm)':>10s}{'d bubble':>10s}{'Vgas/Vliq for 90%':>20s}{'blower energy kWh/m3 (2 m head, 50% eff.)':>44s}")
for kcm in (1e-5, 1e-4, 1e-3, 1e-2, 1e-1):
    for d_mm in (1.0, 0.1):
        ratio = np.log(10) * (d_mm / 10) / (6 * kcm)
        e = ratio * 1000 * 9.81 * 2.0 / 0.5 / 3.6e6
        say(f"{kcm:10.5f}{d_mm:8.1f}mm{ratio:20.2f}{e:44.4f}")
say()
wmin = R * T * np.log(1e6) * (10e-9 / 500 * 1000)
say(f"Thermodynamic minimum work to concentrate 10 ng/L PFOS a million-fold: {wmin:.2e} J per m3 of water")
say(f"({wmin/3.6e6:.1e} kWh/m3). Real processes spend ~0.1-1 kWh/m3: roughly nine orders above the limit.")
say("The cost is never the separation itself; it is the gas and water moved per unit of interface used.")

with open(os.path.join(HERE, "results.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT))
