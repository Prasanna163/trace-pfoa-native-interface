"""
Picture C (charge-regulated native interface, OH- version) as a calculator for one water.

    python model_calculator.py --nacl 10 --pH 7                 K_i of trace PFOA for all four calibrations
    python model_calculator.py --nacl 10 --pH 7 --explain       every intermediate number, member E4
    python model_calculator.py --nacl 0 --cacl2 0.333 --pH 7    calcium water (CaCl2 in mM; I = 3 x CaCl2)
    python model_calculator.py --zeta -27                       shortcut from a measured zeta potential (mV)
    python model_calculator.py --guide                          the numbers used in 13_model_manual (-> results_model_calculator.txt)

Physics and data are taken unchanged from regulated_interface.py (solve, native); the members and K0 values are the
registered ones (interface_ensemble.py -> results_interface_ensemble.txt, power_pfoa_only.py). Nothing is fitted here.
"""
import argparse
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


NA = 6.022e23
BG = 2.5e-6          # M, background 1:1 electrolyte assumed in every PFAS prediction (as in the registered runs)
# (sites per nm2, log K_OH, log K_H, log K_Ca, K0 in cm)  from results_interface_ensemble.txt Sec. 1 and 2
MEMBERS = {"E1 Creux": (0.0188, 9.40, 0.12, 3.51, 0.0058), "E2 Yang": (0.0281, 8.74, -0.47, 3.07, 0.0070),
           "E3 Takahashi+Najafi": (0.0395, 7.80, -0.38, 2.81, 0.0071), "E4 all labs": (0.0238, 8.52, 0.49, 3.35, 0.0063)}


def pmem(v):
    return {"Ns": v[0] / 6.022e5, "Koh": 10 ** v[1], "Kh": 10 ** v[2], "Kca": 10 ** v[3], "m": 1.0, "CS": np.inf}


def predict(v, nacl_mM, pH, cacl2_mM=0.0, pfoa_ugL=1.0):
    """K_i (cm), Gamma (mol/m2), phi, psi (mV) for trace PFOA (anion, z = -1) in one water"""
    C = pfoa_ugL * 1e-3 / MW                      # mol/m3  (ug/L -> mg/L -> mmol/L = mol/m3)
    phid, phi0, gam = solve(pH, pmem(v), nacl_M=nacl_mM / 1000, cacl2_M=cacl2_mM / 1000, bg_M=BG, C=C, K0=v[4] / 100)
    return {"K_cm": gam / C * 100, "Gamma": gam, "phi": phi0, "psi_mV": -KT * phi0, "C": C}


def explain(v, nacl_mM, pH, cacl2_mM=0.0, pfoa_ugL=1.0):
    p = pmem(v); K0 = v[4] / 100
    say(f"STEP 0  inputs: NaCl {nacl_mM} mM, CaCl2 {cacl2_mM} mM, pH {pH}, PFOA {pfoa_ugL} ug/L, background 1:1 salt {BG*1e6:.1f} uM")
    say(f"        member: N_s = {v[0]} /nm2 (one site per {1/v[0]:.0f} nm2), log K_OH {v[1]}, log K_H {v[2]}, log K_Ca {v[3]}, K0 {v[4]} cm")
    aH, aOH = 10 ** -pH, 10 ** -(14 - pH)
    C = pfoa_ugL * 1e-3 / MW
    cat = 1000 * (nacl_mM / 1000 + aH + aOH + BG) + C
    an = 1000 * (nacl_mM / 1000 + 2 * cacl2_mM / 1000 + aH + aOH + BG) + C
    I = nacl_mM / 1000 + 3 * cacl2_mM / 1000 + aH + aOH + BG
    kap = np.sqrt(2 * F ** 2 * 1000 * I / (EPS * R * T))
    say(f"STEP 1  bulk: a_H = {aH:.2e} M, a_OH = {aOH:.2e} M; monovalent cations {cat:.4g} mol/m3, anions {an:.4g} mol/m3, Ca2+ {cacl2_mM:.4g} mol/m3")
    say(f"        PFOA {C:.3e} mol/m3 ({C*1e6:.2f} nM); ionic strength {I*1000:.4g} mM; Debye length {1e9/kap:.2f} nm")
    say(f"        K_OH a_OH = {p['Koh']*aOH:.3g}, K_H a_H = {p['Kh']*aH:.3g}, K_Ca a_Ca = {p['Kca']*cacl2_mM/1000:.3g}")
    ions = [(+1, cat), (-1, an)] + ([(+2, cacl2_mM)] if cacl2_mM > 0 else [])

    def sig_d(phi):
        return np.sqrt(2 * EPS * R * T * sum(c * np.expm1(z * phi) for z, c in ions))

    say("STEP 2  supply (sites) and demand (diffuse layer) at trial potentials, C/m2:")
    say(f"        {'phi':>6s}{'psi mV':>8s}{'x_OH':>9s}{'theta_OH':>10s}{'sigma_nat':>11s}{'sigma_d':>11s}  supply - demand")
    phi, _, _ = solve(pH, p, nacl_M=nacl_mM / 1000, cacl2_M=cacl2_mM / 1000, bg_M=BG, C=C, K0=K0)[1], 0, 0
    for f in sorted({round(x, 2) for x in (0.2, 0.5, 1.0, 1.5, 2.0)} | {round(phi, 3)}):
        xoh = p["Koh"] * aOH * np.exp(-f); xh = p["Kh"] * aH * np.exp(f); xca = p["Kca"] * cacl2_mM / 1000 * np.exp(2 * f)
        den = 1 + xoh * (1 + xca) + xh
        sn = native(f, pH, p, cacl2_mM / 1000)
        say(f"        {f:6.3f}{-KT*f:8.1f}{xoh:9.3g}{xoh*(1+xca)/den:10.3f}{sn:11.3e}{sig_d(f):11.3e}  {sn-sig_d(f):+.2e}" + ("   <- root" if abs(f - phi) < 1e-6 else ""))
    phid, phi0, gam = solve(pH, p, nacl_M=nacl_mM / 1000, cacl2_M=cacl2_mM / 1000, bg_M=BG, C=C, K0=K0)
    xoh = p["Koh"] * aOH * np.exp(-phi0); xh = p["Kh"] * aH * np.exp(phi0); xca = p["Kca"] * cacl2_mM / 1000 * np.exp(2 * phi0)
    den = 1 + xoh * (1 + xca) + xh
    sn = native(phi0, pH, p, cacl2_mM / 1000)
    say(f"STEP 3  root: phi = {phi0:.4f}, psi = {-KT*phi0:.2f} mV; sites: OH {xoh/den:.3f} (of which with Ca {xoh*xca/den:.3f}), H {xh/den:.4f}, empty {1/den:.3f}")
    say(f"        native charge {sn:.4e} C/m2 = one e- per {1/(sn/F*NA*1e-18):.1f} nm2")
    say(f"STEP 4  PFOA: Boltzmann factor e^(-phi) = {np.exp(-phi0):.4f}; K_i = K0 e^(-phi) = {v[4]} x {np.exp(-phi0):.4f} = {v[4]*np.exp(-phi0):.5f} cm")
    say(f"        Langmuir cap: Gamma_max {GM:.0e} mol/m2; full solution K_i = {gam/C*100:.5f} cm (difference {100*(1-gam/C*100/(v[4]*np.exp(-phi0))):.3f}%)")
    say(f"STEP 5  Gamma = K_i C = {gam:.3e} mol/m2 = {gam*NA*1e-12:.1f} PFOA per um2 (native charges per um2: {sn/F*NA*1e-12:.0f};"
        f" PFOA share of surface charge {F*gam/sn*100:.3f}%)")
    return phi0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nacl", type=float, default=10.0); ap.add_argument("--cacl2", type=float, default=0.0)
    ap.add_argument("--pH", type=float, default=7.0); ap.add_argument("--pfoa", type=float, default=1.0, help="ug/L")
    ap.add_argument("--explain", action="store_true"); ap.add_argument("--zeta", type=float); ap.add_argument("--guide", action="store_true")
    a = ap.parse_args()
    if a.guide:
        guide(); return
    if a.zeta is not None:
        for nm, v in MEMBERS.items():
            say(f"{nm:22s} K_i = K0 e^(e zeta/kT) = {v[4]} x {np.exp(a.zeta/KT):.4f} = {v[4]*np.exp(a.zeta/KT):.5f} cm")
        return
    if a.explain:
        explain(MEMBERS["E4 all labs"], a.nacl, a.pH, a.cacl2, a.pfoa); return
    for nm, v in MEMBERS.items():
        r = predict(v, a.nacl, a.pH, a.cacl2, a.pfoa)
        say(f"{nm:22s} psi {r['psi_mV']:7.1f} mV   K_i {r['K_cm']:.5f} cm   Gamma {r['Gamma']:.3e} mol/m2")


def guide():
    say("=" * 100); say("A. WORKED EXAMPLE, MEMBER E4: 10 mM NaCl, pH 7, 1 ug/L PFOA"); say("=" * 100)
    explain(MEMBERS["E4 all labs"], 10.0, 7.0)
    say(); say("=" * 100); say("B. SAME MEMBER, OTHER WATERS (K_i in cm, ratio to 1 mM NaCl at the same pH)"); say("=" * 100)
    v = MEMBERS["E4 all labs"]
    for pH in (7.0, 5.6):
        base = predict(v, 1.0, pH)["K_cm"]
        for c in (0.1, 1.0, 10.0, 100.0):
            r = predict(v, c, pH)
            say(f"   pH {pH}  NaCl {c:6.1f} mM   psi {r['psi_mV']:7.1f} mV   K_i {r['K_cm']:.5f} cm   ratio {r['K_cm']/base:.2f}")
    k7 = predict(v, 1.0, 7.0)["K_cm"]
    say(f"   pH ratio at 1 mM: K(5.6)/K(7) = {predict(v, 1.0, 5.6)['K_cm']/k7:.2f}")
    for I in (1.0, 10.0):
        rc = predict(v, 0.0, 7.0, cacl2_mM=I / 3); rn = predict(v, I, 7.0)
        say(f"   CaCl2 at I = {I} mM (CaCl2 {I/3:.3f} mM): psi {rc['psi_mV']:.1f} mV, K_i {rc['K_cm']:.5f} cm, Ca/Na {rc['K_cm']/rn['K_cm']:.2f}")
    say(); say("=" * 100); say("C. ALL FOUR MEMBERS: 10 mM vs 1 mM NaCl, pH 7 and 5.6 (the registered contrast)"); say("=" * 100)
    for nm, v in MEMBERS.items():
        r = [predict(v, c, pH) for pH in (7.0, 5.6) for c in (1.0, 10.0)]
        say(f"   {nm:22s} pH 7: psi {r[0]['psi_mV']:.0f} -> {r[1]['psi_mV']:.0f} mV, K {r[0]['K_cm']:.5f} -> {r[1]['K_cm']:.5f} cm, ratio {r[1]['K_cm']/r[0]['K_cm']:.2f}"
            f"   | pH 5.6: ratio {r[3]['K_cm']/r[2]['K_cm']:.2f}")
    say(); say("=" * 100); say("D. SHORTCUT FROM A MEASURED ZETA (Yang 2001 bubbles, 10 mM NaCl, pH 7: -27 mV) against the model's own -16 mV"); say("=" * 100)
    v = MEMBERS["E4 all labs"]
    for z in (-27.0, predict(v, 10.0, 7.0)["psi_mV"]):
        say(f"   zeta {z:6.1f} mV: e^(e zeta/kT) = {np.exp(z/KT):.4f}, K_i = {v[4]} x that = {v[4]*np.exp(z/KT):.5f} cm")
    # self-checks against the registered numbers (power_pfoa_only.py: E4 pH 7 10/1 = 2.72, 100/1 = 4.09; model guide K_i 0.0013/0.0034/0.0052)
    v = MEMBERS["E4 all labs"]
    k = [predict(v, c, 7.0)["K_cm"] for c in (1.0, 10.0, 100.0)]
    assert abs(k[1] / k[0] - 2.72) < 0.02 and abs(k[2] / k[0] - 4.09) < 0.03, k
    assert np.allclose(k, [0.0013, 0.0034, 0.0052], atol=6e-5), k
    open(os.path.join(HERE, "results_model_calculator.txt"), "w", encoding="utf-8").write("\n".join(OUT))


if __name__ == "__main__":
    main()
