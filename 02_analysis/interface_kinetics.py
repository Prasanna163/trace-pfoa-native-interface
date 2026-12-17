"""
Time for trace PFOA to go from the bulk to the air-water interface, with no flow (molecular transport, not the bubble column).

Three steps in series, each with its own time:
  A  bulk diffusion to the subsurface. Henry isotherm (trace) + diffusion: Ward-Tordai with a linear isotherm has the closed form
       Gamma(t)/Gamma_eq = 1 - exp(t/tau) erfc(sqrt(t/tau)),   tau = K_i^2 / D
     The surface needs the PFOA of a layer K_i thick; K_i is set by the equilibrium model (model_calculator.py).
  B  crossing the native double layer (the repelled anion climbs e^(phi(x)) over ~1/kappa).
     Time ~ int_0^L e^(phi(x)) dx * L / D, the Smoluchowski mean first-passage time over the layer, bounded here by L^2 e^(phi0) / D.
  C  the last nanometre: entering the adsorbed state. Unknown; MD (task M1) gives W(z). With W(z) and D, the interface's own
     kinetic rate is k_a = 1 / int (e^(W/kT) / D) dz over any hump before the well; its time is K_i / k_a.
     Step C slows the total only if K_i/k_a > K_i^2/D, i.e. a hump higher than ln(D_layer_rate / (D/K_i)).
D: bracket 3e-10 to 1e-9 m2/s (Schaefer et al. 2019 range for PFAAs, PFOA's own value not read). Illustrative well for the residence
time: flat, 1 nm wide, depth chosen so that int(e^(-W/kT) - 1) dz = K0 (as in the deck's MD slide); illustrative, not MD.
Run: python interface_kinetics.py -> results_interface_kinetics.txt
"""
import os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfcx

HERE = os.path.dirname(os.path.abspath(__file__))
mc = {"__file__": os.path.join(HERE, "model_calculator.py"), "__name__": "mc"}
exec(open(mc["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], mc)
F, R, T, EPS, KT = mc["F"], mc["R"], mc["T"], mc["EPS"], mc["KT"]
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


frac = lambda x: 1 - erfcx(np.sqrt(x))           # exp(x) erfc(sqrt(x)) = erfcx(sqrt(x)), stable for large x
x_at = lambda f: brentq(lambda x: frac(x) - f, 1e-12, 1e12)
X = {f: x_at(f) for f in (0.5, 0.9, 0.99)}
say("Ward-Tordai, linear isotherm: fraction of equilibrium reached at t = x tau:  "
    + ", ".join(f"{int(f*100)}% at x = {x:.3g}" for f, x in X.items()))
say("   (slow tail: 1 - fraction ~ 1/sqrt(pi x); the last 10% takes 30x longer than the first half)")
DS = (3e-10, 5e-10, 1e-9)
v = mc["MEMBERS"]["E4 all labs"]
COND = [(7.0, 0.1), (7.0, 1.0), (7.0, 10.0), (7.0, 100.0), (5.6, 1.0), (5.6, 10.0), (5.6, 100.0)]

say()
say("=" * 110)
say("A. BULK -> SUBSURFACE: time to 50 / 90 / 99% of equilibrium on a still, clean surface (member E4; other members within ~2x in K_i^2)")
say("=" * 110)
say(f"{'water':18s}{'psi mV':>8s}{'K_i um':>8s}" + "".join(f"{f'D {D:.0e}: 50/90/99%':>30s}" for D in DS))
for pH, c in COND:
    r = mc["predict"](v, c, pH); Ki = r["K_cm"] / 100
    cells = []
    for D in DS:
        tau = Ki ** 2 / D
        cells.append(" / ".join(f"{X[f]*tau:.3g}" for f in (0.5, 0.9, 0.99)) + " s")
    say(f"pH {pH}, {c:5.1f} mM {r['psi_mV']:8.1f}{Ki*1e6:8.1f}" + "".join(f"{s:>30s}" for s in cells))
kmax = max(mc["predict"](vv, c, pH)["K_cm"] / 100 for vv in mc["MEMBERS"].values() for pH, c in COND)
say(f"   largest K_i over all members: {kmax*1e6:.1f} um -> tau {kmax**2/1e-9:.1f} to {kmax**2/3e-10:.1f} s")
C = 1e-3 / mc["MW"]                                 # mol/m3 at 1 ug/L
spacing = (C * 6.022e23) ** (-1 / 3)
say(f"   one molecule's view: at 1 ug/L the PFOA molecules are {spacing*1e6:.2f} um apart; diffusing that far takes {spacing**2/(2*5e-10)*1e3:.1f} ms (D 5e-10)")

say()
say("=" * 110)
say("B. CROSSING THE NATIVE DOUBLE LAYER (repelled anion), upper bound L^2 e^(phi0) / D with L = 3/kappa, D = 5e-10")
say("=" * 110)
for pH, c in COND:
    r = mc["predict"](v, c, pH)
    I = c / 1000 + 2.5e-6 + 10 ** -pH + 10 ** -(14 - pH)
    kap = np.sqrt(2 * F ** 2 * 1000 * I / (EPS * R * T)); L = 3 / kap
    say(f"   pH {pH}, {c:5.1f} mM: Debye {1e9/kap:5.1f} nm, psi {r['psi_mV']:6.1f} mV, e^phi0 {np.exp(r['phi']):6.1f} -> at most {L**2*np.exp(r['phi'])/5e-10*1e6:8.2f} us")

say()
say("=" * 110)
say("C. THE LAST NANOMETRE: when would a barrier matter, and how long does a molecule stay? (D 5e-10, E4)")
say("=" * 110)
K0 = v[4] / 100
w = 1e-9
depth = np.log(K0 / w + 1)                          # flat well 1 nm wide: w (e^depth - 1) = K0
say(f"   K0 = {v[4]} cm = {K0*1e6:.0f} um. A flat 1 nm well needs depth {depth:.1f} kT = {depth*R*T/1000:.1f} kJ/mol (illustrative)")
for pH, c in ((7.0, 1.0), (7.0, 10.0), (5.6, 100.0)):
    Ki = mc["predict"](v, c, pH)["K_cm"] / 100
    kD = 5e-10 / Ki                                  # diffusion supply velocity scale, m/s
    kfree = 5e-10 / w                                # interface rate with no hump: D / (1 nm)
    hump = np.log(kfree / kD)
    resid = Ki / kfree * np.exp(0)                   # tau_des = K_i / k_a with k_a = k_free, K_i = k_a / k_d
    say(f"   pH {pH}, {c:5.1f} mM: K_i {Ki*1e6:5.1f} um; diffusion-limited supply D/K_i = {kD*1e6:.1f} um/s; no-hump interface rate D/1nm = {kfree:.2f} m/s")
    say(f"        -> interface step slows things only if a hump > {hump:.1f} kT ({hump*R*T/1000:.0f} kJ/mol) sits before the well;"
        f" residence time of one adsorbed molecule (no hump) ~ K_i/k_a = {resid*1e6:.0f} us")

open(os.path.join(HERE, "results_interface_kinetics.txt"), "w", encoding="utf-8").write("\n".join(OUT))
