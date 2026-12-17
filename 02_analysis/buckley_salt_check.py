"""
Test Model 1's electrostatic factor against Buckley's foam-column k' for PFOA (2026-11-23).

Data (same rig: 8 L column, Mazzei venturi, 23 C, RO water, SDS co-foamer, k' fitted with Gamma = k' C and Sauter radius):
  Buckley et al. 2023, Water Res. 230, 119532, Table 3:   0.5 mM NaCl, SDS (pool 15 ppm)  k' = 2.3 +- 0.3 um;  Triton X-100: 27.0 +- 5.0 um
  Buckley et al. 2022, Sep. Purif. Technol. 286, 120508, Table 2:  10 mM NaCl k' = 0.00187 cm;  100 mM NaCl k' = 0.00726 cm  (SDS dosed 3.5 mg/min)
Model 1: K = K0 exp(-phi), phi = -e psi / kT. Invert each k' to phi with K0 of each member, then to an effective surface charge by
Gouy-Chapman (1:1, Grahame): sigma = sqrt(8 eps eps0 kT n) sinh(phi/2). Constant-charge test: does one sigma explain all salts?
shortcut: pure Gouy-Chapman on an SDS-laden surface (no Na+ binding to SDS, no change of SDS adsorption with salt); upgrade with an SDS isotherm.
Run: python buckley_salt_check.py
"""
import numpy as np

kT_e = 8.617e-5 * 296.15                      # V at 23 C
EPS = 77.9 * 8.854e-12                        # water at 23 C
K0 = {"E1": 58e-6, "E2": 70e-6, "E3": 71e-6, "E4": 63e-6}   # m, PFOA uncharged-surface constant (model_calculator MEMBERS, rounded)
SDS = {0.5e-3: 2.3e-6, 10e-3: 18.7e-6, 100e-3: 72.6e-6}    # NaCl M -> k' (m)
BG = (0.0, 0.15e-3)                           # extra 1:1 background (RO water 10 uS/cm, SDS itself), bracket


def gc(c):                                    # Grahame prefactor, C/m2, for 1:1 at c mol/L
    return np.sqrt(8 * EPS * 1.380649e-23 * 296.15 * c * 1e3 * 6.02214e23)


for m, k0 in K0.items():
    print(f"{m}, K0 = {k0*1e6:.0f} um")
    sig = {}
    for c, k in SDS.items():
        phi = np.log(k0 / k)
        s = [gc(c + b) * np.sinh(phi / 2) for b in BG]
        sig[c] = s
        print(f"   NaCl {c*1e3:6.1f} mM  k' {k*1e6:5.1f} um -> phi {phi:6.2f}, psi {-phi*kT_e*1e3:7.1f} mV, sigma {s[0]:.2e} to {s[1]:.2e} C/m2"
              f" ({abs(s[0])/1.602e-19*1e-18:.4f}-{abs(s[1])/1.602e-19*1e-18:.4f} e/nm2)")
    s0 = np.mean([sig[0.5e-3][0], sig[0.5e-3][1], sig[10e-3][0], sig[10e-3][1]])   # constant charge from the two low-salt points
    for c in (0.5e-3, 10e-3, 100e-3):
        phi = 2 * np.arcsinh(s0 / gc(c + 0.075e-3))
        print(f"   constant sigma {s0:.2e} C/m2 -> predicted k'({c*1e3:g} mM) = {k0*np.exp(-phi)*1e6:5.1f} um (measured {SDS[c]*1e6:.1f})")
    print(f"   Triton reference, 0.5 mM: measured 27.0 +- 5.0 um = {27/k0/1e6:.2f} K0")

assert abs(np.log(63e-6 / 18.7e-6) - 1.2146) < 1e-3     # self-check of the inversion at 10 mM, E4


# ---------------------------------------------------------------- Vo et al. 2023 (Chemosphere 310, 136869), SI Table S4: log Ki (m) in landfill leachate
# leachate (main text): pH 7.8, Na 1215.6, K 577.2, Ca 86.5, Mg 55.0 mg/L, TOC 825 mg/L; same lab and co-foamers as Buckley 2023 (0.5 mM NaCl, Table 3, um)
import os
print("\nVo 2023 leachate vs Buckley 2023 (0.5 mM NaCl): k' in um and ratio leachate / 0.5 mM")
VO = {"SDS": {"PFHxS": -3.97, "PFOA": -3.72, "PFOS": -3.67, "6:2 FTS": -3.74},
      "Triton": {"PFBS": -5.50, "PFHxS": -3.83, "PFOA": -3.79, "PFOS": -3.80, "6:2 FTS": -3.82},
      "SB3-12": {"PFBS": -4.42, "PFHxS": -3.33, "PFOA": -3.31, "PFOS": -3.26, "6:2 FTS": -3.34},
      "CTAB": {"PFBS": -3.76, "PFHxS": -2.89, "PFOA": -2.90, "PFOS": -3.04, "6:2 FTS": -3.08}}
BU = {"SDS": {"PFHxS": 0.6, "PFOA": 2.3, "PFOS": 3.9, "6:2 FTS": 2.5},
      "Triton": {"PFBS": 4.3, "PFHxS": 24.6, "PFOA": 27.0, "PFOS": 44.4, "6:2 FTS": 24.7},
      "SB3-12": {"PFBS": 38.1, "PFHxS": 118.6, "PFOA": 111.0, "PFOS": 71.2, "6:2 FTS": 99.0},
      "CTAB": {"PFBS": 106.9, "PFHxS": 79.6, "PFOA": 81.5, "PFOS": 93.7, "6:2 FTS": 82.9}}
for cs in VO:
    print(f"   {cs:7s} " + ";  ".join(f"{p} {10**v*1e6:6.0f} ({10**v*1e6/BU[cs][p]:5.1f}x)" for p, v in VO[cs].items()))
mc = {"__file__": os.path.join(os.path.dirname(os.path.abspath(__file__)), "model_calculator.py"), "__name__": "mc"}
exec(open(mc["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], mc)
na = 1215.6 / 22.99 + 577.2 / 39.10            # mM monovalent (K treated as Na)
ca = 86.5 / 40.08 + 55.0 / 24.31               # mM divalent (Mg treated as Ca: the model has a Ca constant only)
for m, v in mc["MEMBERS"].items():
    kl = mc["predict"](v, na, 7.8, ca, 30)["K_cm"] * 1e4
    kn = mc["predict"](v, na, 7.8, 0.0, 30)["K_cm"] * 1e4
    k5 = [mc["predict"](v, 0.5, p, 0.0, 30)["K_cm"] * 1e4 for p in (5.6, 7.0)]
    print(f"   Model 1 {m:20s}: leachate (Na+K {na:.0f} mM, Ca+Mg {ca:.1f} mM, pH 7.8) {kl:5.1f} um (no divalent {kn:5.1f}); K0 {v[4]*1e4:.0f};"
          f" 0.5 mM NaCl pH 5.6 / 7: {k5[0]:.1f} / {k5[1]:.1f} um -> clean-surface ratio {kl/k5[0]:.1f} to {kl/k5[1]:.1f}x")
