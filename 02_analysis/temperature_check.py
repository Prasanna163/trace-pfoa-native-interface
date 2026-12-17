"""Temperature sensitivity of the charge-regulated interface (picture C), calibration E4.

What changes with T here: kT (Boltzmann factors), the permittivity of water eps_r(T), and the ionic product pKw(T)
(so a_OH at a fixed pH changes). What is held FIXED: Ns, K_OH, K_H, K0 (their enthalpies are unknown). So this shows
only the electrostatic part of the T dependence; a van 't Hoff term exp(-dH/RT) for K0 and K_OH would come on top.
eps_r(T): Malmberg & Maryott 1956 fit. pKw: standard table values (0-40 C). Viscosity: standard table, for kinetics.
Run: python temperature_check.py  -> results_temperature_check.txt
"""
import numpy as np
from scipy.optimize import brentq

F, R, E0 = 96485.0, 8.314, 8.854e-12
NA = 6.022e23
Ns = 0.0238e18 / NA          # E4: sites per nm2 -> mol/m2
KOH, KH = 10 ** 8.52, 10 ** 0.49
PKW = {10: 14.53, 20: 14.17, 25: 13.995, 35: 13.68}
ETA = {10: 1.306, 20: 1.002, 25: 0.890, 35: 0.719}     # mPa s
BG = 2.5e-6


def eps_r(t):
    return 87.740 - 0.40008 * t + 9.398e-4 * t ** 2 - 1.410e-6 * t ** 3


def solve(tC, pH, nacl_M):
    T = tC + 273.15
    eps = eps_r(tC) * E0
    aOH = 10 ** (pH - PKW[tC]); aH = 10 ** -pH
    acid = aH + aOH + BG
    c = 1000 * (nacl_M + acid)                       # mol/m3, 1:1
    def native(p):
        xoh = KOH * aOH * np.exp(-p); xh = KH * aH * np.exp(p)
        return F * Ns * (xoh - xh) / (1 + xoh + xh)
    def sig_d(p):
        return np.sqrt(8 * eps * R * T * c) * np.sinh(p / 2)
    p = brentq(lambda p: sig_d(p) - native(p), -5, 25)
    lam = np.sqrt(eps * R * T / (2 * F ** 2 * c)) * 1e9
    return p, -p * R * T / F * 1000, np.exp(-p), lam


out = []
def say(s): print(s); out.append(s)
say("Picture C, E4 constants held fixed; only kT, eps_r(T) and pKw(T) change. Trace PFOA, NaCl, pH 7.")
say(f"{'T (C)':>6} {'eps_r':>6} {'pKw':>6} {'eta mPa s':>9} | {'1 mM: psi mV':>12} {'Ki/K0':>6} {'Debye nm':>8} | {'10 mM: psi':>10} {'Ki/K0':>6} | {'ratio 10/1':>10}")
ref = {}
for t in (10, 20, 25, 35):
    p1, s1, k1, l1 = solve(t, 7.0, 1e-3)
    p10, s10, k10, l10 = solve(t, 7.0, 1e-2)
    ref[t] = (k1, k10)
    say(f"{t:>6} {eps_r(t):6.1f} {PKW[t]:6.2f} {ETA[t]:9.3f} | {s1:12.1f} {k1:6.3f} {l1:8.2f} | {s10:10.1f} {k10:6.3f} | {k10/k1:10.2f}")
say("")
say("Check: at 25 C this should reproduce the manuscript model (E4): -41.3 mV at 1 mM and -15.6 mV at 10 mM.")
say("Relative change in Ki/K0 between 20 and 25 C (the spread of the published experiments): "
    f"1 mM {ref[20][0]/ref[25][0]:.3f}x, 10 mM {ref[20][1]/ref[25][1]:.3f}x")
say("Note: at fixed pH, lower T means higher pKw, i.e. less OH- at the same pH, so fewer occupied sites.")
open(__file__.replace("temperature_check.py", "results_temperature_check.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
