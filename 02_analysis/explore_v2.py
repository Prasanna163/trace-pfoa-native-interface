"""
Exploration v2: test nonspecific double-layer theory against real published numbers.

Data used (all read from full texts saved in 01_literature/fulltext/):
  ZHOU   Zhou et al. 2026, Langmuir 42, 6623, Table 2: equilibrium surface tension of 0.4 mM
         KPFOS and PFOA with no salt, 100 mM NaCl, 10 mM CaCl2, 100 mM CaCl2.
  COST   Costanza et al. 2019, ES&T Lett. 6, 487, Table 1: Langmuir/Szyszkowski fits
         (Gamma_max, b) for PFOA and PFOS in ultrapure water and three groundwater TDS levels.
  BRUS   Brusseau 2019 (PMC6374777) Table 1: K_i in deionised water at 0.1 mg/L.
  LYU    Lyu & Brusseau 2020 (PMC7654434) Table 1: column retardation vs NaCl at 1 mg/L PFOA.

Model: Davies isotherm + Grahame equation for arbitrary ion mixtures, Langmuir saturation,
surface pressure  Pi = -R T Gm ln(1 - Gamma/Gm) + Pi_el,  Pi_el = (RT/F) * int_0^phi sigma dphi'.
Optional native interface charge: fixed (sigma0) or regulated (B*exp(-phi)).
No ion-specific parameter anywhere.

Run: python explore_v2.py   -> results_v2.txt, fig3..fig6
"""
import os
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
RT = R * T
A = 2 * EPS * RT / F**2          # Grahame constant, mol/m  (Gamma^2 = A * sum c_i(...))
G0 = 72.0                        # mN/m
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def gsum(phi, ions):
    """sum_i c_i (exp(z_i*phi) - 1); negative surface with reduced potential -phi."""
    return sum(c * np.expm1(z * phi) for z, c in ions)


def sigma_of_phi(phi, ions):
    return F * np.sqrt(max(A * gsum(phi, ions), 0.0))


def solve(c, K0, Gm, ions, sigma0=0.0, B=0.0):
    """Anionic surfactant at bulk conc c (mol/m3). Returns Gamma (mol/m2), phi."""
    def gam(phi):
        x = K0 * c * np.exp(-phi)
        return x / (1 + x / Gm)

    def resid(phi):
        return sigma_of_phi(phi, ions) - (F * gam(phi) + sigma0 + B * np.exp(-phi))
    phi = brentq(resid, 0.0, 45.0, xtol=1e-14, rtol=1e-12)
    return gam(phi), phi


def surface_pressure(c, K0, Gm, ions):
    g, phi = solve(c, K0, Gm, ions)
    pel, _ = quad(lambda p: sigma_of_phi(p, ions), 0, phi, limit=200)
    return (-RT * Gm * np.log(1 - g / Gm) + RT / F * pel) * 1000.0, g, phi   # mN/m


def ions_for(c, counter_z1=True, nacl=0.0, cacl2=0.0, extra=()):
    """Ion list for an anionic surfactant with a monovalent counterion plus added salts (mol/m3)."""
    cat1 = nacl + (c if counter_z1 else 0.0) + 2.5e-3
    an1 = nacl + 2 * cacl2 + c + 2.5e-3
    ions = [(+1, cat1), (-1, an1)]
    if cacl2 > 0:
        ions.append((+2, cacl2))
    ions.extend(extra)
    return ions


# =====================================================================================
say("=" * 80)
say("A. THE VALENCE LADDER (analytic result, checked numerically)")
say("=" * 80)
say("High-potential, low-coverage limit with counterion of valence z:")
say("   Gamma = (K0*c)^(z/(z+2)) * (A*c_M)^(1/(z+2))")
say("so the Freundlich exponent is n = z/(z+2) with added salt, (z+1)/(z+2) for the pure z-valent salt.")
say(f"{'counterion':12s}{'n (salt added)':>16s}{'n (no salt)':>14s}{'salt exponent':>15s}{'numerical n':>13s}")
for z, name in ((1, "Na+"), (2, "Ca2+"), (3, "La3+")):
    K0, Gm = 1e-3, 1e3      # big Gm = no saturation, to isolate the power law
    cM = 1.0
    cs = np.logspace(-2.5, -1.5, 5)
    gs = []
    for c in cs:
        ions = [(+z, cM), (-1, z * cM + c), (+1, c)]
        gs.append(solve(c, K0, Gm, ions)[0])
    nnum = np.polyfit(np.log(cs), np.log(gs), 1)[0]
    say(f"{name:12s}{z/(z+2):16.3f}{(z+1)/(z+2):14.3f}{1/(z+2):15.3f}{nnum:13.3f}")
say("Consequences, none needing a fitted ion parameter:")
say(" 1. Gamma depends on c*c_M^(1/z): the mean ionic activity of the (PFAS, counterion) salt.")
say("    This IS the Wang & Niven a* collapse, derived, and it says when the collapse must fail (Henry regime).")
say(" 2. Published Freundlich exponents near 0.65 (Stults 2023 assumption; Schaefer-type fits) = 2/3, the no-salt Na rung.")
say(" 3. A divalent ion takes over the layer when c_Ca/c_Na > exp(-phi): at phi=4 (100 mV) that is 2% of the sodium.")
say(" 4. Ca/Na enhancement grows as (K0*c)^(1/6): larger for long chains, as Alraigi 2026 and Zhou 2026 report.")
say(" 5. Apparent chain-length sensitivity at fixed c is K0^(z/(z+2)): 1/3 with Na, 1/2 with Ca, 3/5 with La.")

# =====================================================================================
say()
say("=" * 80)
say("B. ZHOU 2026: does 10 mM CaCl2 beat 100 mM NaCl without any Ca-specific binding?")
say("=" * 80)
zhou = {
    "KPFOS": dict(c=0.4, none=43.540, na100=42.714, ca10=27.317, ca100=21.175, acid=False),
    "PFOA":  dict(c=0.4, none=52.562, na100=49.115, ca10=43.488, ca100=37.848, acid=True),
}
conds = [("none", dict()), ("na100", dict(nacl=100.0)), ("ca10", dict(cacl2=10.0)), ("ca100", dict(cacl2=100.0))]
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, (name, d) in zip(axes, zhou.items()):
    obs = np.array([G0 - d[k] for k, _ in conds])

    def model(p, which=range(4)):
        K0, Gm = 10 ** p[0], 10 ** p[1]
        return np.array([surface_pressure(d["c"], K0, Gm, ions_for(d["c"], **conds[i][1]))[0] for i in which])

    # (i) fit K0 and Gm to the two sodium-type conditions only, then PREDICT both calcium conditions
    fitA = least_squares(lambda p: model(p, [0, 1]) - obs[[0, 1]], x0=[-3.5, -5.5],
                         bounds=([-6, -6.3], [-1, -4.8]))
    predA = model(fitA.x)
    # (ii) fit to all four
    fitB = least_squares(lambda p: model(p) - obs, x0=fitA.x, bounds=([-6, -6.3], [-1, -4.8]))
    predB = model(fitB.x)
    say(f"{name}, 0.4 mM.  Surface pressure Pi = 72 - gamma (mN/m)")
    say(f"   {'condition':16s}{'observed':>10s}{'pred (fit no-Ca only)':>24s}{'pred (fit all 4)':>18s}")
    for (k, _), o, a, b in zip(conds, obs, predA, predB):
        say(f"   {k:16s}{o:10.1f}{a:24.1f}{b:18.1f}")
    say(f"   fit no-Ca only: K0 = {10**fitA.x[0]*100:.4f} cm, Gm = {10**fitA.x[1]*1e6:.2f} umol/m2 "
        f"({10**fitA.x[1]*6.022e23/1e18:.2f} molecules/nm2)")
    say(f"   fit all four : K0 = {10**fitB.x[0]*100:.4f} cm, Gm = {10**fitB.x[1]*1e6:.2f} umol/m2, rms error {np.sqrt(np.mean((predB-obs)**2)):.1f} mN/m")
    order_obs = obs[2] > obs[1]; order_mod = predA[2] > predA[1]
    say(f"   '10 mM CaCl2 lowers tension more than 100 mM NaCl': observed {order_obs}, predicted without Ca binding {order_mod}")
    x = np.arange(4)
    ax.bar(x - 0.27, obs, 0.27, label="Zhou 2026 measured")
    ax.bar(x, predA, 0.27, label="GC theory, fitted to no-Ca rows")
    ax.bar(x + 0.27, predB, 0.27, label="GC theory, fitted to all rows")
    ax.set_xticks(x); ax.set_xticklabels(["no salt", "100 mM NaCl", "10 mM CaCl2", "100 mM CaCl2"], fontsize=8)
    ax.set_ylabel("surface pressure (mN/m)"); ax.set_title(f"{name} 0.4 mM"); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig3_zhou2026_test.png"), dpi=160)

# =====================================================================================
say()
say("=" * 80)
say("C. COSTANZA 2019: groundwater-ion series at low PFAS concentration")
say("=" * 80)
say("Their Table 1 (their convention: Gibbs prefactor 1 everywhere). K = Gamma_max / b:")
cost = {  # TDS mg/L : (Gmax mg/m2, b mg/L)
    "PFOA": {0: (0.38, 14.7), 40: (0.41, 4.8), 400: (0.63, 3.5), 1700: (0.63, 2.7)},
    "PFOS": {0: (1.28, 18.4), 40: (1.47, 3.5), 400: (1.39, 1.1), 1700: (1.36, 1.0)},
}
MW = {"PFOA": 414.07, "PFOS": 499.1}
say(f"{'TDS mg/L':>9s}{'PFOA K (cm)':>14s}{'PFOS K (cm)':>14s}{'PFOS/PFOA':>11s}")
for tds in (0, 40, 400, 1700):
    ka = cost["PFOA"][tds][0] / cost["PFOA"][tds][1] * 0.1
    ks = cost["PFOS"][tds][0] / cost["PFOS"][tds][1] * 0.1
    say(f"{tds:9d}{ka:14.4f}{ks:14.4f}{ks/ka:11.1f}")
say("Enhancement 40 -> 400 mg/L TDS: PFOA x%.1f, PFOS x%.1f.  400 -> 1700: PFOA x%.2f, PFOS x%.2f" % (
    (0.63/3.5)/(0.41/4.8), (1.39/1.1)/(1.47/3.5), (0.63/2.7)/(0.63/3.5), (1.36/1.0)/(1.39/1.1)))
say("-> saturation above roughly 400 mg/L TDS (about 10 mM): the salt effect is spent by then.")
say("-> PFOA in divalent-bearing groundwater at ~10 mM: K = 0.018 cm, versus 0.0032 cm in 10 mM NaCl")
say("   (Brusseau). A 5.6-fold gap at similar ionic strength. Brusseau & Van Glubt 2021 nevertheless report")
say("   'similar' K in NaCl and synthetic groundwater. These two groups disagree by a factor of ~5: UNRESOLVED.")

# Predict the Costanza Pi(c) curves from pure GC. Assumed composition per 400 mg/L TDS (ASSUMPTION,
# SI not read): Ca 1.5 mM, Mg 0.7 mM, Na 1.2 mM, K 0.06 mM, anions as monovalent equivalent.
def gw_ions(tds, c):
    f = tds / 400.0
    div, mono = 2.2 * f, 1.26 * f
    return [(+1, mono + c + 2.5e-3), (+2, div), (-1, mono + 2 * div + c + 2.5e-3)] if tds > 0 else ions_for(c)

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, comp, cmax in zip(axes, ("PFOA", "PFOS"), (25.0, 90.0)):
    cm = np.logspace(-1, np.log10(cmax), 12)            # mg/L
    cmol = cm / MW[comp]

    def obs_pi(tds):
        gmax, b = cost[comp][tds]
        return RT * (gmax * 1e-3 / MW[comp]) * np.log(1 + cm / b) * 1000

    def mod_pi(p, tds):
        return np.array([surface_pressure(c, 10 ** p[0], 10 ** p[1], gw_ions(tds, c))[0] for c in cmol])

    fit = least_squares(lambda p: np.concatenate([mod_pi(p, t) - obs_pi(t) for t in (0, 40, 400, 1700)]),
                        x0=[-3.3, -5.6], bounds=([-6, -6.5], [-1, -4.8]))
    say(f"{comp}: one (K0, Gm) pair for all four waters, no ion-specific parameter: "
        f"K0 = {10**fit.x[0]*100:.4f} cm, Gm = {10**fit.x[1]*1e6:.2f} umol/m2")
    for tds, col in zip((0, 40, 400, 1700), ("C0", "C1", "C2", "C3")):
        o, m = obs_pi(tds), mod_pi(fit.x, tds)
        say(f"   TDS {tds:5d}: rms {np.sqrt(np.mean((o-m)**2)):.2f} mN/m over Pi range {o.min():.2f}-{o.max():.1f} mN/m;"
            f"  Pi at 1 mg/L obs {np.interp(1.0, cm, o):.2f} / model {np.interp(1.0, cm, m):.2f}")
        ax.loglog(cm, o, "o", color=col, ms=4, label=f"Costanza fit, TDS {tds}")
        ax.loglog(cm, m, "-", color=col)
    ax.set_xlabel(f"{comp} (mg/L)"); ax.set_ylabel("surface pressure (mN/m)")
    ax.set_title(f"{comp}: points = published fits, lines = GC theory"); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig4_costanza2019_test.png"), dpi=160)
say("CAVEAT: groundwater composition is assumed, and the 'observed' points are Costanza's own smooth fits.")

# =====================================================================================
say()
say("=" * 80)
say("D. BRUSSEAU 2019 TABLE 1: what the deionised-water K_i values already contain")
say("=" * 80)
pfca = [("PFAA", 1, 1.52e-7), ("PFPrA", 2, 7.14e-7), ("PFBA", 3, 1.72e-6), ("PFPeA", 4, 5.84e-6),
        ("PFHxA", 5, 2.20e-5), ("PFHpA", 6, 5.76e-5), ("PFOA", 7, 2.32e-4), ("PFNA", 8, 9.34e-4),
        ("PFDA", 9, 3.72e-3), ("PFUnA", 10, 1.90e-2)]
n = np.array([p[1] for p in pfca]); lk = np.log10([p[2] for p in pfca])
sl, ic = np.polyfit(n, lk, 1)
say(f"PFCA series in DI water: {sl:.3f} log units per CF2 (x{10**sl:.2f}; {sl*2.303*RT/1000:.2f} kJ/mol).")
say("Alraigi 2026 abstract: 4.2 kJ/mol per CF2 (x5.4). The DI series under-states it by a factor "
    f"{sl*2.303*RT/1000/4.2:.2f} in free energy.")
say("Neutral versus anionic with the SAME C8F17 tail, both in DI water:")
say(f"   8:1 FTOH (neutral)  K = 1.66e-2 cm ;  PFNA (anion) K = 9.34e-4 cm ;  ratio x{1.66e-2/9.34e-4:.1f} = {np.log10(1.66e-2/9.34e-4):.2f} log")
say("   Brusseau's electrolyte line sits 1.1 log above the DI line. Brusseau 2019 lists FTOH as an unexplained")
say("   outlier (>1 log error) and suggests hydrogen bonding. Simpler reading: the neutral molecule is the")
say("   electrostatics-free reference, and the 'outlier' measures the electrostatic penalty paid by the anion in DI.")
say("   Of the 1.1 log DI-to-electrolyte offset, 0.30 log is only the Gibbs prefactor convention (x = 2 vs 1).")

# =====================================================================================
say()
say("=" * 80)
say("E. THE LINEAR REGIME: three candidate mechanisms and what separates them")
say("=" * 80)
c1 = 1.0 / 414.07
K_anchor = 0.0032e-2      # m, PFOA at 10 mM NaCl, reported for 10 ug/L (Brusseau et al. 2021, WR 117405)
c_anchor = 0.01 / 414.07  # FIX 2026-11-12: anchor concentration is 10 ug/L, not 1 mg/L
Gm = 4e-6


def K_of(c, K0, na, sigma0=0.0, B=0.0, ca=0.0):
    return solve(c, K0, Gm, ions_for(c, nacl=na, cacl2=ca), sigma0=sigma0, B=B)[0] / c


def calibrate(sigma0=0.0, B=0.0):
    """K0 such that K(10 ug/L, 10 mM NaCl) = anchor."""
    return 10 ** brentq(lambda lk: np.log(K_of(c_anchor, 10 ** lk, 10.0, sigma0, B) / K_anchor), -7, -1)


models = {
    "M1 self-charging only": dict(),
    "M2 fixed native charge 0.0104 C/m2": dict(sigma0=0.0104),
    "M3 regulated native charge": dict(B=0.0052),
}
say("All three calibrated to the same anchor: K = 0.0032 cm at 10 ug/L PFOA in 10 mM NaCl (Brusseau et al. 2021).")
say("Native-charge parameters are the values fitted to Lyu 2018 in fit_lyu2018.py (sigma0 = 0.0104 C/m2, B = 0.0052).")
say("Lyu & Brusseau 2020 columns (1 mg/L): R = 1.2, 1.7, 2.0, 2.4 at 1, 5, 10, 100 mM NaCl; tabulated air-water")
say("term 0.08, 0.23, 0.56, 0.84. Relative to 10 mM: 0.14, 0.41, 1, 1.5.  Tension: DI 0.001 cm, 0.1 M 0.0082 cm.")
hdr = f"{'':36s}{'K0 cm':>9s}{'1 mM':>7s}{'5 mM':>7s}{'100 mM':>8s}{'DI':>7s}{'K(1ug/L)/K(1mg/L)':>20s}{'trace: 10mM/1mM':>17s}"
say(hdr)
say(f"{'observed (relative to 10 mM)':36s}{'':9s}{0.14:7.2f}{0.41:7.2f}{1.5:8.2f}{'0.07-0.3':>7s}{'~1 claimed':>20s}{'unknown':>17s}")
res = {}
for name, kw in models.items():
    K0 = calibrate(**kw)
    r = [K_of(c1, K0, s, **kw) / K_of(c1, K0, 10.0, **kw) for s in (1.0, 5.0, 100.0, 0.0)]   # relative to 10 mM at 1 mg/L
    lin = K_of(1e-3 / 414.07, K0, 10.0, **kw) / K_of(c1, K0, 10.0, **kw)
    tr = K_of(1e-6, K0, 10.0, **kw) / K_of(1e-6, K0, 1.0, **kw)
    res[name] = (K0, kw)
    say(f"{name:36s}{K0*100:9.4f}{r[0]:7.2f}{r[1]:7.2f}{r[2]:8.2f}{r[3]:7.2f}{lin:20.2f}{tr:17.2f}")
say("Reading: no model reproduces the steep 1-to-10 mM step in the column data (0.14); the step is steeper than")
say("any double-layer law allows for a 1:1 salt unless a fixed charge is being screened (M2, limit K ~ c_salt).")
say("The column point at 1 mM rests on R = 1.2, so it is weak evidence. The decisive, cheap discriminators are:")
say("  (i)  K(1 ug/L)/K(1 mg/L) at 10 mM NaCl: M1 predicts a large rise, M3 almost none.")
say("  (ii) salt dependence at trace level: M1 predicts none at all, M2 and M3 predict a large one.")
say("  (iii) the sign test below.")
say()
say("Surface potential implied at the PFAS-free interface (mV) versus literature bubble zeta potentials")
say("(from memory, to verify: roughly -35 to -65 in DI, -20 to -30 in 10 mM NaCl at pH 6-7, near 0 in 10 mM CaCl2):")
for name, kw in list(models.items())[1:]:
    K0 = res[name][0]
    row = []
    for s in (0.0, 1.0, 10.0, 100.0):
        row.append(-25.69 * solve(1e-9, K0, Gm, ions_for(1e-9, nacl=s), **kw)[1])
    say(f"   {name:36s} DI {row[0]:6.0f}   1 mM {row[1]:6.0f}   10 mM {row[2]:6.0f}   100 mM {row[3]:6.0f}")
say()
say("Sign test at trace level (10 ng/L), ratio K(10 mM NaCl) / K(1 mM NaCl):")
say(f"{'':36s}{'anionic PFAS':>14s}{'cationic PFAS':>15s}{'neutral PFAS':>14s}")
for name, kw in models.items():
    K0 = res[name][0]
    p10 = solve(1e-9, K0, Gm, ions_for(1e-9, nacl=10.0), **kw)[1]
    p1 = solve(1e-9, K0, Gm, ions_for(1e-9, nacl=1.0), **kw)[1]
    say(f"{name:36s}{np.exp(p1-p10):14.2f}{np.exp(p10-p1):15.2f}{1.0:14.2f}")
say("An image-charge (Onsager-Samaras) estimate for a headgroup 0.25 nm below the surface gives at most x1.3")
say("between DI and 0.1 M for either sign, so it cannot mimic the sign flip.")
say()
say("Critical concentration where the isotherm leaves linearity (K down 20%), 10 mM NaCl, mg/L:")
say(f"{'':36s}{'GenX-like':>11s}{'PFOA':>8s}{'PFOS-like':>11s}   (Brusseau 2021 'critical reference concentration': 30, 10, 1)")
for name, kw in models.items():
    K0 = res[name][0]
    row = []
    for fK, mw in ((0.3, 330.0), (1.0, 414.1), (10.0, 500.1)):
        Kt = K_of(1e-9, K0 * fK, 10.0, **kw)
        row.append(10 ** brentq(lambda lc: K_of(10 ** lc, K0 * fK, 10.0, **kw) / Kt - 0.8, -8, 2) * mw)
    say(f"{name:36s}{row[0]:11.2f}{row[1]:8.2f}{row[2]:11.3f}")
say("(K0 multipliers 0.3 and 10 for GenX and PFOS are rough placeholders.)")

# figure: the discriminating experiment
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4))
cs = np.logspace(-7, -1.5, 60)
for (name, kw), col in zip(models.items(), ("C3", "C0", "C2")):
    K0 = res[name][0]
    axes[0].loglog(cs * 414.07 * 1000, [K_of(c, K0, 10.0, **kw) * 100 for c in cs], color=col, label=name)
    ss = np.logspace(-1, 2.3, 40)
    axes[1].loglog(ss, [K_of(1e-8, K0, s, **kw) * 100 for s in ss], color=col, label=name + ", anion")
    if kw:
        axes[1].loglog(ss, [K0 * 100 * np.exp(solve(1e-9, K0, Gm, ions_for(1e-9, nacl=s), **kw)[1]) for s in ss],
                       color=col, ls="--", label=name + ", cation")
axes[0].axhline(0.0032, color="grey", lw=0.6)
axes[0].set_xlabel("PFOA (ug/L) in 10 mM NaCl"); axes[0].set_ylabel("K_i (cm)")
axes[0].set_title("Test 1: is the isotherm linear below 1 mg/L?"); axes[0].legend(fontsize=7)
axes[1].set_xlabel("NaCl (mM), PFAS at 4 ng/L"); axes[1].set_ylabel("K_i (cm), same K0 for both signs")
axes[1].set_title("Test 2: trace-level salt effect and its sign"); axes[1].legend(fontsize=6)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig5_discriminating_tests.png"), dpi=160)

with open(os.path.join(HERE, "results_v2.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT))
