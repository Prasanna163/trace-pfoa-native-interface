"""
Low-salt native potential of picture C: diagnostics and one physically motivated fix.

Part 1 (diag): registered members E1-E4 against the bubble zeta data at low salt; the PFAS salt ratios that the
               measured zeta potentials themselves imply if PFAS feels the zeta potential; the mean-field bound on the
               salt exponent.
Part 2 (slip <d_nm>): zeta is measured at a slip plane a distance d outside the plane where the charge and the PFAS
               head sit. Gouy-Chapman decay: tanh(phi_zeta/4) = tanh(phi_0/4) exp(-kappa d). Each member's site
               constants are refitted to its own zeta data with this mapping (protocol of interface_ensemble.py), K0 is
               refitted on Lyu's six transport points only, and the pH and Li tests are run unchanged.
Criteria (written in 05_findings/low_salt_prereg.md before part 2 was run).
"""
import os
import sys
import json
import numpy as np
from scipy.optimize import least_squares, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


REG = {"E1 Creux": (0.0188, 9.40, 0.12, 3.51), "E2 Yang": (0.0281, 8.74, -0.47, 3.07),
       "E3 Takahashi+Najafi": (0.0395, 7.80, -0.38, 2.81), "E4 all labs": (0.0238, 8.52, 0.49, 3.35)}
SETS = {"E1 Creux": ("creux",), "E2 Yang": ("yang",), "E3 Takahashi+Najafi": ("taka", "naj"),
        "E4 all labs": ("creux", "yang", "taka", "naj")}
D = [0.0]          # slip-plane distance (nm) used by zeta_s


def kappa_nm(pH, nacl_M=0.0, cacl2_M=0.0, bg_M=0.0):
    I = nacl_M + 3 * cacl2_M + 10 ** -pH + 10 ** -(14 - pH) + bg_M
    return np.sqrt(I) / 0.304


def zeta_s(pH, p, **kw):
    """potential (mV) at the slip plane, d nm outside the charge/PFAS plane"""
    phi0 = solve(pH, p, **kw)[0]
    if D[0] == 0.0:
        return -KT * phi0
    k = kappa_nm(pH, kw.get("nacl_M", 0.0), kw.get("cacl2_M", 0.0), kw.get("bg_M", 0.0))
    return -KT * 4 * np.arctanh(np.tanh(phi0 / 4) * np.exp(-k * D[0]))


assert abs(zeta_s(7.0, {"Ns": 0.0238 / 6.022e5, "Koh": 10 ** 8.52, "Kh": 10 ** 0.49, "Kca": 10 ** 3.35, "m": 1.0, "CS": np.inf},
                  nacl_M=1e-2) - zeta(7.0, {"Ns": 0.0238 / 6.022e5, "Koh": 10 ** 8.52, "Kh": 10 ** 0.49, "Kca": 10 ** 3.35, "m": 1.0, "CS": np.inf}, nacl_M=1e-2)) < 1e-9


def resid_sets(x, sets, bgT=2e-6):
    p, bgC = unpack(x)
    r = []
    if "creux" in sets:
        for pH, rows in CREUX.items():
            r += [(zeta_s(pH, p, nacl_M=c, bg_M=bgC) - z) / SD for c, z in rows]
    if "yang" in sets:
        for pH, rows in YANG.items():
            r += [(zeta_s(pH, p, nacl_M=c) - z) / SD for c, z in rows]
    if "taka" in sets:
        r += [(zeta_s(5.8, p, nacl_M=c, bg_M=bgT) - z) / SD for c, z in TAKA]
    if "naj" in sets:
        r += [(zeta_s(pH, p, nacl_M=1e-2) - z) / SD for pH, z in NAJ]
    for pH, ca, d in YCA:
        r.append((zeta_s(pH, p, nacl_M=1e-2, cacl2_M=ca) - zeta_s(pH, p, nacl_M=1e-2) - d) / SDCA)
    r.append(zeta_s(2.4, p, nacl_M=1e-4) / 3.0)
    return np.array(r)


def diag():
    say("=" * 100); say("1. REGISTERED MEMBERS AGAINST BUBBLE ZETA AT LOW SALT (model minus data, mV)"); say("=" * 100)
    for nm, (ns, koh, kh, kca) in REG.items():
        p = {"Ns": ns / 6.022e5, "Koh": 10 ** koh, "Kh": 10 ** kh, "Kca": 10 ** kca, "m": 1.0, "CS": np.inf}
        rows = []
        for pH, pts in YANG.items():
            rows += [f"Yang pH{pH} {c*1e3:g}mM {zeta(pH, p, nacl_M=c) - z:+.0f}" for c, z in pts if c <= 1e-2]
        for c, z in TAKA[1:]:
            rows.append(f"Taka pH5.8 {c*1e3:g}mM {zeta(5.8, p, nacl_M=c, bg_M=2e-6) - z:+.0f}")
        for pH in (5, 7):
            rows += [f"Creux pH{pH} {c*1e3:g}mM {zeta(pH, p, nacl_M=c, bg_M=3e-4) - z:+.0f}" for c, z in CREUX[pH] if 1e-3 <= c <= 1e-2]
        say(f"{nm:22s} " + "; ".join(rows))
    say("   (positive = model less negative than the measurement)")
    say(); say("=" * 100); say("2. PFAS SALT RATIOS IMPLIED DIRECTLY BY MEASURED ZETA (K ~ exp(-e psi/kT) with psi = zeta)"); say("=" * 100)
    interp = lambda pts, c: np.interp(np.log10(c), np.log10([q[0] for q in pts]), [q[1] for q in pts])
    for lab, pts, pH in (("Yang", YANG[5.6], 5.6), ("Yang", YANG[7.0], 7.0), ("Takahashi", TAKA[1:], 5.8), ("Creux", CREUX[7], 7.0), ("Creux", CREUX[5], 5.0)):
        z15, z10, z1 = interp(pts, 1.5e-3), interp(pts, 1e-2), interp(pts, 1e-3)
        say(f"{lab:10s} pH {pH}: zeta 1 / 1.5 / 10 mM = {z1:.0f} / {z15:.0f} / {z10:.0f} mV -> K(10)/K(1.5) {np.exp(-(z15 - z10) / KT):.2f}, K(10)/K(1) {np.exp(-(z1 - z10) / KT):.2f}")
    say(f"   observed PFOA: Li 2021 NaCl 10/1.5 = {li_k[('NaCl', 10)] / li_k[('NaCl', 1.5)]:.2f};  Lyu 2020 10/1 = {0.56 / 0.08:.1f} (1 mM point from a retardation factor of 1.2)")
    say(); say("=" * 100); say("3. MEAN-FIELD BOUND ON THE SALT EXPONENT"); say("=" * 100)
    say("For a monovalent anion feeding a diffuse layer of fixed charge, d ln K / d ln c = tanh(phi/2) < 1; a charge that grows with salt")
    say("(regulated sites) lowers it further. Observed: Lyu 0.66 (1->5 mM), 1.28 (5->10 mM), 0.18 (10->100 mM); Li 0.46 (1.5->10 mM, pH 5.6).")
    for e in (0.46, 0.66, 0.85):
        say(f"   exponent {e:.2f} needs at least tanh(phi/2) = {e:.2f}: |psi| >= {2 * np.arctanh(e) * KT:.0f} mV throughout the range")
    say("   Lyu 5->10 mM (1.28) exceeds the bound for any mean-field screening model.")


def run_slip(d):
    D[0] = d
    free = [0, 1, 2, 3, 6]
    res = {}
    for nm, sets in SETS.items():
        best = None
        for x0 in ([-7.4, 8.5, 0.5, 3.3, 1.0, 4.0, -3.6], [-6.5, 7.0, 0.5, 3.3, 1.0, 4.0, -4.5], [-7.8, 10.0, 0.5, 3.3, 1.0, 4.0, -5.0]):
            x0 = np.array(x0)

            def f(xf):
                x = x0.copy(); x[free] = xf; return resid_sets(x, sets)
            try:
                s = least_squares(f, np.clip(x0[free], LB[free] + 1e-6, UB[free] - 1e-6), bounds=(LB[free], UB[free]))
            except Exception:
                continue
            if best is None or s.cost < best[1]:
                x = x0.copy(); x[free] = s.x; best = (x, s.cost)
        x = best[0]; p, _ = unpack(x)
        own = resid_sets(x, sets)[:-10] * SD
        r = minimize_scalar(lambda lk: sum(((np.log10(Kcm(p, c, s, 10 ** lk, 0)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA),
                            bounds=(-6, -1), method="bounded")
        K0 = 10 ** r.x
        kp = {pH: Kcm(p, 1.0, 10.0, K0, 0, pH=pH) for pH, *_ in PHT}
        lyu = {I: Kcm(p, 1.0, I, K0, 0) / Kcm(p, 1.0, 10.0, K0, 0) for I in (1.0, 5.0, 100.0)}
        out = {"sites_nm2": p["Ns"] * 6.022e5, "lgKOH": x[1], "lgKH": x[2], "lgKCa": x[3], "rms_own_mV": float(np.sqrt(np.mean(own ** 2))),
               "K0_cm": K0 * 100, "lyu_chi2": float(r.fun), "pH5": kp[5] / kp[7], "pH6": kp[6] / kp[7], "pH8": kp[8] / kp[7], "lyu": lyu}
        for pHli in (5.6, 7.0):
            pr = {}
            for salt, I in LI:
                C = 6.8e-3 / MW
                pr[(salt, I)] = solve(pHli, p, nacl_M=I / 1000 if salt == "NaCl" else 0.0, cacl2_M=I / 3000 if salt == "CaCl2" else 0.0,
                                      bg_M=2.5e-6, C=C, K0=K0)[2] / C * 100
            rv = [pr[a] / pr[b] for _, a, b in RAT]
            dev = [((np.log10(v) - np.log10(li_k[a] / li_k[b])) / 0.08) ** 2 for v, (_, a, b) in zip(rv, RAT)]
            out[f"li_{pHli}"] = {"ratios": rv, "chi2": sum(dev), "chi2_NaCl": sum(dev[:2])}
        ph1 = solve(7.0, p, nacl_M=1e-3, bg_M=2.5e-6)[1]
        out["pred_10_1_pH7"] = float(np.exp(-(solve(7.0, p, nacl_M=1e-2, bg_M=2.5e-6)[1] - ph1)))
        out["psi0_pH7_1_10_100"] = [float(-KT * solve(7.0, p, nacl_M=c, bg_M=2.5e-6)[1]) for c in (1e-3, 1e-2, 1e-1)]
        res[nm] = out
    say(f"slip distance d = {d} nm")
    say(f"{'member':22s}{'rmsz':>6s}{'K0 cm':>8s}{'Lyu chi2':>9s}{'pH5':>6s}{'pH6':>6s}{'pH8':>6s}{'Lyu 1/10':>9s}{'5/10':>6s}{'100/10':>7s}"
        f"{'Li NaCl10/1.5 pH5.6':>21s}{'chi2 5.6':>9s}{'chi2 7':>8s}{'chiNa 5.6':>10s}{'chiNa 7':>8s}{'10/1 pH7':>9s}{'psi0 1/10/100':>16s}")
    for nm, o in res.items():
        say(f"{nm:22s}{o['rms_own_mV']:6.1f}{o['K0_cm']:8.4f}{o['lyu_chi2']:9.1f}{o['pH5']:6.2f}{o['pH6']:6.2f}{o['pH8']:6.2f}"
            f"{o['lyu'][1.0]:9.2f}{o['lyu'][5.0]:6.2f}{o['lyu'][100.0]:7.2f}{o['li_5.6']['ratios'][0]:21.2f}{o['li_5.6']['chi2']:9.1f}"
            f"{o['li_7.0']['chi2']:8.1f}{o['li_5.6']['chi2_NaCl']:10.1f}{o['li_7.0']['chi2_NaCl']:8.1f}{o['pred_10_1_pH7']:9.2f}"
            f"{' / '.join(f'{v:.0f}' for v in o['psi0_pH7_1_10_100']):>16s}")
    json.dump({k: {kk: (vv if not isinstance(vv, dict) else {str(a): b for a, b in vv.items()}) for kk, vv in v.items()} for k, v in res.items()},
              open(os.path.join(HERE, f"low_salt_slip_{d}.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    if sys.argv[1] == "diag":
        diag()
    else:
        run_slip(float(sys.argv[2]))
    open(os.path.join(HERE, f"results_low_salt_{'_'.join(sys.argv[1:])}.txt"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
