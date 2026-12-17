"""
Fit competing interfacial-electrostatics models to ONE internally consistent dataset:
PFOA K_ai measured by miscible-displacement transport in the same 0.35-mm quartz sand,
same laboratory, same method, water saturation 0.67-0.68, pH 7.

  Lyu et al. 2018, ES&T 52:7745, Table 1 / text (10 mM NaCl):
      C0 = 1, 0.1, 0.01 mg/L  ->  K_ai = 0.0021, 0.0027, 0.0040 cm
  Lyu & Brusseau 2020, STOTEN 713:136744, Table 1 (C0 = 1 mg/L), AWIA = K_ai*A_i/theta_w:
      NaCl 1, 5, 10, 100 mM  ->  AWIA = 0.08, 0.23, 0.56, 0.84
      Saturations agree within 0.01, so K_ai(I) = 0.0021 * AWIA(I)/0.56.

Models (no ion-specific parameter unless stated):
  M1   self-charging Davies + Grahame                      params: K0
  M2   + fixed native interface charge sigma0               params: K0, sigma0
  M3   + regulated native charge B*exp(-phi)                params: K0, B
  S1   M1 + Na+ Stern binding to adsorbed headgroups        params: K0, Kb
  S2   M2 + Na+ Stern binding                               params: K0, sigma0, Kb
Stern binding: fraction of adsorbed headgroups neutralised theta = Kb*cNa*e^phi/(1+Kb*cNa*e^phi).

Weights: log10 error SD 0.05 for the three concentration points and the 10/100 mM points,
0.10 for 5 mM, 0.30 for 1 mM (that point rests on a total R of 1.2, so AWIA = 0.08 is poorly resolved).

Run: python fit_transport_set.py  -> results_transport_fit.txt, fig6_transport_fit.png
"""
import os
import numpy as np
from scipy.optimize import brentq, least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
F, R, T = 96485.0, 8.314, 298.15
EPS = 78.4 * 8.854e-12
A = 2 * EPS * R * T / F**2
GM = 4e-6
MW = 414.07
CO2 = 2.5e-3
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def solve(c, nacl, K0, sigma0=0.0, B=0.0, Kb=0.0):
    cna = nacl + c + CO2
    ions = [(+1, cna), (-1, nacl + c + CO2)]

    def gam(phi):
        x = K0 * c * np.exp(-phi)
        return x / (1 + x / GM)

    def theta(phi):
        y = Kb * cna * np.exp(phi)
        return y / (1 + y)

    def resid(phi):
        sgc = F * np.sqrt(max(A * sum(ci * np.expm1(z * phi) for z, ci in ions), 0.0))
        return sgc - (F * gam(phi) * (1 - theta(phi)) + sigma0 + B * np.exp(-phi))
    phi = brentq(resid, 0.0, 45.0, xtol=1e-14, rtol=1e-12)
    return gam(phi), phi


def K_cm(cmgL, nacl, **p):
    c = cmgL / MW
    return solve(c, nacl, **p)[0] / c * 100


data = [  # (C0 mg/L, NaCl mM, K_ai cm, log10 SD, label)
    (1.0, 10.0, 0.0021, 0.05, "Lyu 2018, 1 mg/L"),
    (0.1, 10.0, 0.0027, 0.05, "Lyu 2018, 0.1 mg/L"),
    (0.01, 10.0, 0.0040, 0.05, "Lyu 2018, 0.01 mg/L"),
    (1.0, 1.0, 0.0021 * 0.08 / 0.56, 0.30, "Lyu & Brusseau 2020, 1 mM"),
    (1.0, 5.0, 0.0021 * 0.23 / 0.56, 0.10, "Lyu & Brusseau 2020, 5 mM"),
    (1.0, 100.0, 0.0021 * 0.84 / 0.56, 0.05, "Lyu & Brusseau 2020, 100 mM"),
]
cm = np.array([d[0] for d in data]); na = np.array([d[1] for d in data])
kobs = np.array([d[2] for d in data]); sd = np.array([d[3] for d in data])

specs = {
    "M1 self-charging": (["K0"], [-4.5], [(-7, -1)]),
    "M2 + fixed native charge": (["K0", "sigma0"], [-4.0, -2.0], [(-7, -1), (-5, -0.5)]),
    "M3 + regulated native charge": (["K0", "B"], [-4.0, -2.0], [(-7, -1), (-5, 1)]),
    "S1 + Na Stern binding": (["K0", "Kb"], [-4.0, -1.0], [(-7, -1), (-4, 2)]),
    "S2 native charge + Stern": (["K0", "sigma0", "Kb"], [-4.0, -2.0, -1.0], [(-7, -1), (-5, -0.5), (-4, 2)]),
}


def kwargs(names, x):
    return {n: 10 ** v for n, v in zip(names, x)}


def pred(names, x):
    p = kwargs(names, x)
    return np.array([K_cm(c, s, **p) for c, s in zip(cm, na)])


say("Dataset: PFOA K_ai from transport, one sand, one laboratory (values in cm):")
for d in data:
    say(f"   {d[4]:30s} NaCl {d[1]:5.0f} mM  C0 {d[0]:5.2f} mg/L  K_ai {d[2]:.5f}  (log SD {d[3]})")
say()
say(f"{'model':30s}{'k':>3s}{'chi2':>8s}{'AICc':>8s}   parameters")
fits = {}
n = len(data)
for name, (names, x0, bnds) in specs.items():
    best = None
    for jitter in (0.0, 0.7, -0.7, 1.4):
        try:
            f = least_squares(lambda x: (np.log10(pred(names, x)) - np.log10(kobs)) / sd,
                              np.array(x0) + jitter * np.array([0] + [1] * (len(x0) - 1)),
                              bounds=([b[0] for b in bnds], [b[1] for b in bnds]))
        except ValueError:
            continue
        if best is None or f.cost < best.cost:
            best = f
    k = len(names)
    chi2 = 2 * best.cost
    aicc = chi2 + 2 * k + (2 * k * (k + 1)) / (n - k - 1) if n - k - 1 > 0 else np.nan
    fits[name] = (names, best.x, chi2, aicc)
    ptxt = ", ".join(f"{nm} = {10**v:.3g}" + (" cm" if nm == "K0" else (" C/m2" if nm == "sigma0" else (" m3/mol" if nm == "Kb" else ""))) for nm, v in zip(names, best.x))
    ptxt = ptxt.replace(f"K0 = {10**best.x[0]:.3g} cm", f"K0 = {10**best.x[0]*100:.3g} cm")
    say(f"{name:30s}{k:3d}{chi2:8.2f}{aicc:8.2f}   {ptxt}")
say("(AICc = chi2 + 2k + 2k(k+1)/(n-k-1), n = 6; lower is better; differences under 2 are not decisive.)")
say()
say("Predicted K_ai (cm) at each data point:")
say(f"{'':30s}" + "".join(f"{d[4][-9:]:>12s}" for d in data))
say(f"{'observed':30s}" + "".join(f"{k:12.5f}" for k in kobs))
for name, (names, x, chi2, aicc) in fits.items():
    say(f"{name:30s}" + "".join(f"{v:12.5f}" for v in pred(names, x)))
say()
say("What each fitted model predicts for the deciding experiment (PFOA at 10 ng/L):")
say(f"{'':30s}{'K 1 mM':>10s}{'K 10 mM':>10s}{'K 100 mM':>10s}{'anion 10/1':>12s}{'cation 10/1':>13s}{'psi0 10 mM (mV)':>17s}")
for name, (names, x, chi2, aicc) in fits.items():
    p = kwargs(names, x)
    ks = [K_cm(1e-5, s, **p) for s in (1.0, 10.0, 100.0)]
    p1 = solve(1e-5 / MW, 1.0, **p)[1]; p10 = solve(1e-5 / MW, 10.0, **p)[1]
    say(f"{name:30s}{ks[0]:10.5f}{ks[1]:10.5f}{ks[2]:10.5f}{np.exp(p1-p10):12.2f}{np.exp(p10-p1):13.2f}{-25.69*p10:17.0f}")
say("(Cation column assumes a cationic PFAS with the same K0 and no effect of its own on the potential.)")

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4))
cgrid = np.logspace(-3.5, 0.5, 40); sgrid = np.logspace(-0.3, 2.2, 40)
for (name, (names, x, _, _)), col in zip(fits.items(), ("C3", "C0", "C2", "C1", "C4")):
    p = kwargs(names, x)
    axes[0].loglog(cgrid * 1000, [K_cm(c, 10.0, **p) for c in cgrid], color=col, label=name)
    axes[1].loglog(sgrid, [K_cm(1.0, s, **p) for s in sgrid], color=col, label=name)
axes[0].errorbar(cm[:3] * 1000, kobs[:3], yerr=kobs[:3] * (10 ** sd[:3] - 1), fmt="ko", label="Lyu 2018 (transport)")
axes[1].errorbar(na[[0, 3, 4, 5]], kobs[[0, 3, 4, 5]], yerr=kobs[[0, 3, 4, 5]] * (10 ** sd[[0, 3, 4, 5]] - 1), fmt="ks",
                 label="Lyu 2018 / Lyu & Brusseau 2020")
axes[0].set_xlabel("PFOA input (ug/L), 10 mM NaCl"); axes[0].set_ylabel("K_ai (cm)"); axes[0].legend(fontsize=7)
axes[0].set_title("Concentration dependence")
axes[1].set_xlabel("NaCl (mM), PFOA 1 mg/L"); axes[1].set_ylabel("K_ai (cm)"); axes[1].legend(fontsize=7)
axes[1].set_title("Salt dependence")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig6_transport_fit.png"), dpi=160)
open(os.path.join(HERE, "results_transport_fit.txt"), "w", encoding="utf-8").write("\n".join(OUT))
