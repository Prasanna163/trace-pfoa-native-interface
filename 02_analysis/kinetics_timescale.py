"""
How long does trace PFOA take to reach its equilibrium K_i on a rising bubble? (Q2 of the protocol)

Realistic level: time scales, not a full kinetic model.
- Henry isotherm (trace), so a bubble surface needs PFOA from a liquid layer K_i thick. Supply by convective diffusion
  through the bubble's boundary layer:  dGamma/dt = k_L (C - Gamma/K_i)  ->  Gamma/Gamma_eq = 1 - exp(-t/tau),  tau = K_i/k_L.
- k_L for the two limits of the bubble surface (the big unknown at trace level):
    immobile (contaminated, rigid-sphere drag):  Sh = 2 + 0.6 Re^1/2 Sc^1/3   (Ranz-Marshall / Froessling), U from Schiller-Naumann
    mobile (clean surface):                      Sh = (2/sqrt(pi)) (Re Sc)^1/2 (Boussinesq/Higbie),  U from Levich drag, capped at 0.35 m/s
- Quiescent flat surface (no convection, e.g. a static film): tau = K_i^2 / D  (Henry-isotherm diffusion-controlled adsorption).
- Electrostatic barrier: the repelled anion crosses the native double layer. Extra resistance int(e^(phi(x)) - 1) dx / D with the
  Gouy-Chapman profile tanh(phi/4) = tanh(phi0/4) e^(-kappa x); reported as a fraction of the boundary-layer resistance 1/k_L.
D for PFOA: not read from a source. Schaefer et al. 2019 (J. Environ. Eng. 145(11), doi 10.1061/(ASCE)EE.1943-7870.0001585) measured
PFAA diffusivities of 0.45e-5 to 2.5e-5 cm2/s (range seen in a search snippet only; PFOA's own value not read), so D = 3e-10 to 1e-9 m2/s
is carried as a bracket. shortcut: k_L correlations are for single spheres in still liquid; swarms, wakes and shape oscillation
(d > ~1.5 mm) are ignored; upgrade only if Q2 fails.
Run: python kinetics_timescale.py -> results_kinetics_timescale.txt
"""
import os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
mc = {"__file__": os.path.join(HERE, "model_calculator.py"), "__name__": "mc"}
exec(open(mc["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], mc)
OUT = []
F, R, T, EPS, KT = mc["F"], mc["R"], mc["T"], mc["EPS"], mc["KT"]


def say(s=""):
    print(s, flush=True); OUT.append(s)


g, rho, mu = 9.81, 997.0, 8.9e-4
nu = mu / rho
DS = (3e-10, 5e-10, 1e-9)
DIAM = (0.3e-3, 0.5e-3, 1.0e-3, 2.0e-3)
HEIGHTS = (0.3, 1.0)


def u_rigid(d):
    f = lambda U: (24 / (U * d / nu)) * (1 + 0.15 * (U * d / nu) ** 0.687) * 0.5 * rho * U ** 2 * np.pi * d ** 2 / 4 - rho * g * np.pi * d ** 3 / 6
    return brentq(f, 1e-5, 2.0)


def u_mobile(d):
    return min(g * d ** 2 / (36 * nu), 0.35)


def kL(d, U, D, mobile):
    Re, Sc = U * d / nu, nu / D
    Sh = 2 / np.sqrt(np.pi) * np.sqrt(Re * Sc) if mobile else 2 + 0.6 * Re ** 0.5 * Sc ** (1 / 3)
    return Sh * D / d


# K_i range over the four members and the registered conditions (main matrix + S1 calcium)
K = []
for v in mc["MEMBERS"].values():
    for pH in (7.0, 5.6):
        for c in (0.1, 1.0, 10.0, 100.0):
            K.append((mc["predict"](v, c, pH)["K_cm"] / 100, f"pH {pH}, {c} mM"))
    for I in (1.0, 10.0):
        K.append((mc["predict"](v, 0.0, 7.0, cacl2_mM=I / 3)["K_cm"] / 100, f"CaCl2 I={I} mM"))
kmin, kmax = min(K), max(K)
kmain = max(k for k in K if "CaCl2" not in k[1])
say(f"K_i over members and conditions: {kmin[0]*1e6:.1f} um ({kmin[1]}) to {kmax[0]*1e6:.1f} um ({kmax[1]}); main matrix max {kmain[0]*1e6:.1f} um ({kmain[1]})")
say("   (1 um = 1e-4 cm; K_i in cm x 1e4 = um)")

say()
say("=" * 112)
say("1. RISING BUBBLE: time constant tau = K_i / k_L (s) and fraction of equilibrium reached at the top of the column")
say("=" * 112)
say(f"{'surface':9s}{'d mm':>6s}{'U m/s':>7s}{'Re':>6s}{'D m2/s':>9s}{'k_L um/s':>10s}{'tau, K main max (s)':>16s}{'t in 0.3 m / 1 m (s)':>22s}{'reached, 0.3 m / 1 m':>30s}")
worst = {}
for mobile in (False, True):
    for d in DIAM:
        U = u_mobile(d) if mobile else u_rigid(d)
        for D in DS:
            k = kL(d, U, D, mobile)
            tau = kmain[0] / k
            t = [H / U for H in HEIGHTS]
            fr = [1 - np.exp(-x / tau) for x in t]
            worst[(mobile, d, D)] = (tau, fr)
            say(f"{'mobile' if mobile else 'immobile':9s}{d*1e3:6.1f}{U:7.3f}{U*d/nu:6.0f}{D:9.1e}{k*1e6:10.1f}{tau:16.2f}"
                f"{f'{t[0]:.1f} / {t[1]:.1f}':>22s}{f'{fr[0]:.4f} / {fr[1]:.4f}':>30s}")
say(f"   tau uses the largest main-matrix K_i ({kmain[0]*1e6:.1f} um); the S1 calcium extrapolation ({kmax[0]*1e6:.1f} um) is {kmax[0]/kmain[0]:.2f}x slower.")
say("   mobile 2 mm: velocity capped at 0.35 m/s (real bubbles that size wobble); treat that row as rough.")

say()
say("=" * 112)
say("2. WHAT AN UNDER-EQUILIBRATED BUBBLE DOES TO THE MEASURED SALT RATIO (worst immobile case per bubble size, D = 3e-10, 0.3 m column)")
say("=" * 112)
v = mc["MEMBERS"]["E4 all labs"]
for d in DIAM:
    U = u_rigid(d); k = kL(d, U, 3e-10, False); t = 0.3 / U
    meas = {c: (lambda Ki: Ki * (1 - np.exp(-t * k / Ki)))(mc["predict"](v, c, 7.0)["K_cm"] / 100) for c in (1.0, 10.0, 100.0)}
    true = {c: mc["predict"](v, c, 7.0)["K_cm"] / 100 for c in (1.0, 10.0, 100.0)}
    say(f"   d {d*1e3:.1f} mm: apparent 10/1 ratio {meas[10]/meas[1]:.3f} (true {true[10]/true[1]:.3f}), 100/1 {meas[100]/meas[1]:.3f} (true {true[100]/true[1]:.3f})")

say()
say("=" * 112)
say("3. QUIESCENT FLAT SURFACE (no flow; static film or a resting bubble): tau = K_i^2 / D")
say("=" * 112)
for D in DS:
    say(f"   D {D:.0e}: K_i {kmin[0]*1e6:.0f} um -> {kmin[0]**2/D:.2f} s;  {kmain[0]*1e6:.0f} um -> {kmain[0]**2/D:.1f} s;  {kmax[0]*1e6:.0f} um -> {kmax[0]**2/D:.1f} s")

say()
say("=" * 112)
say("4. DOES THE NATIVE DOUBLE LAYER SLOW THE ARRIVAL? extra resistance of crossing it vs the boundary layer (E4, D = 5e-10)")
say("=" * 112)
for pH, c in ((7.0, 0.1), (7.0, 1.0), (7.0, 10.0), (5.6, 1.0)):
    phi0 = mc["predict"](v, c, pH)["phi"]
    I = c / 1000 + 2.5e-6 + 10 ** -pH + 10 ** -(14 - pH)
    kap = np.sqrt(2 * F ** 2 * 1000 * I / (EPS * R * T))
    t0 = np.tanh(phi0 / 4)
    integrand = lambda x: np.exp(4 * np.arctanh(t0 * np.exp(-kap * x))) - 1
    Rel = quad(integrand, 0, 40 / kap, limit=200)[0] / 5e-10
    k = kL(1e-3, u_rigid(1e-3), 5e-10, False)
    say(f"   pH {pH}, {c:5.1f} mM: psi {-KT*phi0:6.1f} mV, Debye {1e9/kap:5.1f} nm, extra resistance {Rel:8.0f} s/m vs 1/k_L {1/k:8.0f} s/m  ->  {100*Rel*k:.2f}% slower")
say("   (an energy barrier from desolvation or headgroup reorientation is not in this; nothing in our data constrains it)")

say()
say("=" * 112)
say("5. HOW MUCH PFOA THE BUBBLES CARRY (sets the signal of the transfer method)")
say("=" * 112)
for d in DIAM:
    say(f"   d {d*1e3:.1f} mm: area per gas volume 6/d = {6/d:.0f} m2/m3; PFOA carried per volume of gas = 6 K_i/d x C = "
        f"{6*kmin[0]/d:.3f} to {6*kmax[0]/d:.3f} x C   (i.e. litres of solution emptied per litre of gas)")

open(os.path.join(HERE, "results_kinetics_timescale.txt"), "w", encoding="utf-8").write("\n".join(OUT))
