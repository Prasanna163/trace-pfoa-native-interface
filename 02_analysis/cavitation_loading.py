"""
How much trace PFOA can reach a cavitation bubble wall in one event? (first look, 2026-11-17)

Two ways a bubble can carry PFOA to its collapse:
  fresh   the wall is new (vapour cavity grown from a tiny nucleus). PFOA arrives by diffusion during the event. Early-time
          Ward-Tordai (Henry isotherm, x = t/tau << 1):  Gamma = 2 C sqrt(D t / pi),  independent of K_i.
          Molecules per bubble (upper bound, wall at its largest area the whole time): N = Gamma * 4 pi R_max^2.
  nucleus a pre-existing gas nucleus that lived long enough to equilibrate: Gamma = K_i C on 4 pi R0^2, then carried along as it grows.
For comparison: PFOA simply dissolved in a shell of thickness delta around the wall at R_max: C 4 pi R_max^2 delta.
Also: does a fresh wall get its native charge (OH- on sites) within the event? OH- delivered 2 c_OH sqrt(D_OH t / pi) vs N_s.
D_OH = 5.3e-9 m2/s is a textbook value (not sourced here); D_PFOA bracket as in interface_kinetics.py.
shortcut: no bubble dynamics (Rayleigh-Plesset), no area change during the event, no convection; upgrade if this ever sets a design number.
Run: python cavitation_loading.py -> results_cavitation_loading.txt
"""
import os
import numpy as np
from scipy.special import erfcx

HERE = os.path.dirname(os.path.abspath(__file__))
mc = {"__file__": os.path.join(HERE, "model_calculator.py"), "__name__": "mc"}
exec(open(mc["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], mc)
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


NA = 6.022e23
C = 1e-3 / mc["MW"]                      # mol/m3 at 1 ug/L
v = mc["MEMBERS"]["E4 all labs"]
KI = {c: mc["predict"](v, c, 7.0)["K_cm"] / 100 for c in (1.0, 10.0, 100.0)}
frac = lambda x: 1 - erfcx(np.sqrt(x))

say("1. FRESH WALL: fraction of the equilibrium PFOA load reached within one event (pH 7, E4)")
say(f"{'event time':>11s}{'D m2/s':>9s}{'sqrt(Dt) um':>12s}" + "".join(f"{f'{c:g} mM (K {KI[c]*1e6:.0f} um)':>22s}" for c in KI))
for t in (1e-5, 1e-4, 1e-3):
    for D in (3e-10, 1e-9):
        say(f"{t:11.0e}{D:9.0e}{np.sqrt(D*t)*1e6:12.3f}" + "".join(f"{frac(t*D/KI[c]**2)*100:21.3f}%" for c in KI))
say("   at these times the load is 2 C sqrt(Dt/pi) whatever K_i is: salt and pH (the whole equilibrium model) don't change it.")

say()
say("2. DOES A FRESH WALL EVEN GET ITS NATIVE CHARGE IN TIME?  fraction of OH- sites filled by diffusion (E4 sites, D_OH 5.3e-9)")
Ns = v[0] / 6.022e5                      # mol/m2
for pH in (7.0, 9.0):
    cOH = 10 ** (pH - 14) * 1000
    say("   pH {}: ".format(pH) + ", ".join(f"t {t:.0e} s -> {min(1, 2*cOH*np.sqrt(5.3e-9*t/np.pi)/Ns)*100:.2g}%" for t in (1e-5, 1e-4, 1e-3)))
say("   so within one event the wall is close to uncharged if the charge is OH- on sites (impurity charge at ~50 nM would be slower still).")

say()
say("3. PFOA MOLECULES PER BUBBLE AT 1 ug/L (event 1e-4 s, D 5e-10)")
t, D = 1e-4, 5e-10
say(f"{'R_max um':>9s}{'R0 um':>7s}{'fresh wall':>12s}{'nucleus 1 mM':>14s}{'nucleus 10 mM':>15s}{'nucleus 100 mM':>16s}{'dissolved, 10 nm shell':>24s}{'100 nm shell':>14s}")
for Rm in (10e-6, 50e-6, 100e-6):
    for R0 in (1e-6, 5e-6, 10e-6):
        if R0 >= Rm:
            continue
        fresh = 2 * C * np.sqrt(D * t / np.pi) * 4 * np.pi * Rm ** 2 * NA
        nuc = [KI[c] * C * 4 * np.pi * R0 ** 2 * NA for c in KI]
        sh = [C * 4 * np.pi * Rm ** 2 * dl * NA for dl in (10e-9, 100e-9)]
        say(f"{Rm*1e6:9.0f}{R0*1e6:7.0f}{fresh:12.1f}{nuc[0]:14.1f}{nuc[1]:15.1f}{nuc[2]:16.1f}{sh[0]:24.2f}{sh[1]:14.1f}")
say("   (numbers of molecules; fresh wall uses the largest area for the whole event, so it is an upper bound)")

open(os.path.join(HERE, "results_cavitation_loading.txt"), "w", encoding="utf-8").write("\n".join(OUT))


def da_section():
    say()
    say("4. ADSORPTION DAMKOEHLER NUMBER Da = k_L t / K for a fresh wall: steady Sherwood closure vs transient diffusion (D 5e-10)")
    say("   Sherwood, cavity carried with the flow (no slip): Sh = 2, k_L = 2D/d.  Transient (penetration): mean k_L over t = 2 sqrt(D/(pi t)).")
    say("   K: K0 = 0.0063 cm for an uncharged fresh wall (sec. 2), K_i at 10 mM for a charged one.")
    D = 5e-10
    for d in (20e-6, 100e-6, 200e-6):
        for t in (1e-5, 1e-4, 1e-3):
            ks, kp = 2 * D / d, 2 * np.sqrt(D / (np.pi * t))
            say(f"   d {d*1e6:4.0f} um, t {t:.0e} s: k_L Sherwood {ks*1e6:7.1f} um/s, transient {kp*1e6:8.1f} um/s ({kp/ks:5.0f}x);"
                f"  Da with K0: {ks*t/(v[4]/100):.1e} vs {kp*t/(v[4]/100):.1e};  with K_i(10 mM): {ks*t/KI[10.0]:.1e} vs {kp*t/KI[10.0]:.1e}")
    say("   transient Da = 2 sqrt(Dt/pi)/K: the fraction of the equilibrium load reached, as in sec. 1.")


da_section()
open(os.path.join(HERE, "results_cavitation_loading.txt"), "w", encoding="utf-8").write("\n".join(OUT))
