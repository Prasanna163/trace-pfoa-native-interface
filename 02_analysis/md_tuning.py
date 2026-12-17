"""
Test MD-derived changes to picture C (registered C-OH members E1-E4) against the model's existing test data.

Step 1 (python md_tuning.py params): derive the new parameters from the MD coverage series ONLY and freeze them in
         md_tuning_params.json, together with the pass criteria. No experimental PFAS data are read in this step.
Step 2 (python md_tuning.py test):   run baseline and tuned models on every test and write results_md_tuning.txt.

Changes tested (from 15_simulations/coverage_comparison.md):
  F  Frumkin lateral interaction in place of Langmuir:  theta/(1-theta) exp(-2 a theta) = x / Gm,  x = K0 C e^(-phi0).
     Gm and a from the MD surface pressures after subtracting the counter-ion-only Poisson-Boltzmann electrostatic
     pressure (F-el), or from the total MD pressure (F-tot, an upper bound on non-electrostatic repulsion).
  Q  Charge correction near crowded heads: the PFAS charge entering the charge balance is reduced by the MD fraction
     f(Xi) of counter-charge found at or above the head plane, f = Xi/(Xi + c), Xi = 2 pi l_B^2 sigma.
  Depth 0.30 -> 0.27 nm only enters the image-term variant (model 1b), not the registered C-OH members: not tested here.
The trace (Henry) limit is unchanged by F, and Q vanishes as Xi -> 0, so K0 values are kept as registered.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import brentq, least_squares, curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
MEMBERS = {"E1": (0.0188, 9.40, 0.12, 3.51, 0.0058), "E2": (0.0281, 8.74, -0.47, 3.07, 0.0070),
           "E3": (0.0395, 7.80, -0.38, 2.81, 0.0071), "E4": (0.0238, 8.52, 0.49, 3.35, 0.0063)}   # model_calculator.py
pmem = lambda v: {"Ns": v[0] / 6.022e5, "Koh": 10 ** v[1], "Kh": 10 ** v[2], "Kca": 10 ** v[3], "m": 1.0, "CS": np.inf}
NAV, LB_NM, KTV = 6.022e23, 0.715, 0.025693
PJ = os.path.join(HERE, "md_tuning_params.json")
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


# ------------------------------------------------------------------ step 1: parameters from MD only
MD = {"C04": dict(gamma=0.267, pi=0.7, h=4.27 / 2, f=0.06), "C16": dict(gamma=1.05, pi=4.0, h=3.96 / 2, f=0.16),
      "C36": dict(gamma=2.39, pi=19.1, h=3.73 / 2, f=0.29)}   # coverage_comparison.md, sections 6 and 8


def phi_plate(sig_n, h):
    """counter-ions only between two planes 2h apart (nm); sig_n charges per nm2 -> phi0 - phi_mid (units kT/e)"""
    mu = 1 / (2 * np.pi * LB_NM * sig_n)
    u = brentq(lambda u: u * np.tan(u) - h / mu, 1e-12, np.pi / 2 - 1e-12)
    return -2 * np.log(np.cos(u))


def pi_el(gamma, h):
    """electrostatic surface pressure (mN/m) = integral of sigma dpsi = sigma psi0 - int psi0 dsigma"""
    s = np.linspace(1e-6, gamma, 400) * 1e-6 * NAV * 1e-18           # charges / nm2
    ph = np.array([phi_plate(x, h) for x in s])
    sc = s * 1.602e-19 * 1e18                                       # C/m2
    return KTV * (sc[-1] * ph[-1] - np.trapezoid(ph, sc)) * 1e3


assert abs(phi_plate(1e-4, 2.0) / (2.0 * 2 * np.pi * LB_NM * 1e-4) - 1) < 1e-3  # weak charge: uniform counter-ions, phi = h/mu


def frumkin_pi(g, gm, a):
    th = g / gm
    return -gm * 1e-6 * 8.314 * 298.15 * (np.log(1 - th) + a * th ** 2) * 1e3


def derive():
    G = np.array([d["gamma"] for d in MD.values()])
    PI = np.array([d["pi"] for d in MD.values()])
    PE = np.array([pi_el(d["gamma"], d["h"]) for d in MD.values()])
    out = {"pi_el": dict(zip(MD, PE.round(3).tolist()))}
    for tag, target in (("F-el", PI - PE), ("F-tot", PI)):
        # Gm kept at the registered Langmuir value (one new parameter, a); a free-Gm fit is recorded for information only
        gm = GM * 1e6
        (a,), _ = curve_fit(lambda g, a: frumkin_pi(g, gm, a), G, target, p0=(-1.0,), bounds=([-10], [1.9]))
        (gm2, a2), _ = curve_fit(frumkin_pi, G, target, p0=(4.0, -1.0), bounds=([2.40, -10], [20, 1.9]))
        out[tag] = {"Gm_umol": float(gm), "a": float(a), "fit": dict(zip(MD, frumkin_pi(G, gm, a).round(2).tolist())),
                    "target": dict(zip(MD, target.round(2).tolist())),
                    "free_Gm_fit_info": {"Gm_umol": float(gm2), "a": float(a2), "fit": frumkin_pi(G, gm2, a2).round(2).tolist()}}
    xi = np.array([2 * np.pi * LB_NM ** 2 * d["gamma"] * 0.6022 for d in MD.values()])
    fobs = np.array([d["f"] for d in MD.values()])
    c = least_squares(lambda c: xi / (xi + c[0]) - fobs, [10.0]).x[0]
    out["Q"] = {"c": float(c), "xi": xi.round(2).tolist(), "f_obs": fobs.tolist(), "f_fit": (xi / (xi + c)).round(3).tolist()}
    out["criteria"] = {
        "improve": "surface-tension NaCl ratio 0.1/0.01 M toward 5.1, absolute K_i toward the data (log RMS over DI, 0.01, 0.1 M NaCl, 0.01 M CaCl2)",
        "no_regression": "trace tests (Li 2021 six ratios, Lyu 2020 pH series, Lyu salt series, 10/1 mM prediction, Buckley Triton) change by less than 10% or move toward the data",
        "frozen": "Gm, a and c fixed here from MD only; K0 and site constants as registered; no refit to PFAS data"}
    json.dump(out, open(PJ, "w"), indent=1)
    say(json.dumps(out, indent=1))


# ------------------------------------------------------------------ step 2: model with the changes
def solve_t(pH, p, nacl_M=0.0, cacl2_M=0.0, bg_M=0.0, C=0.0, K0=0.0, gm=GM, a=0.0, cq=None, a_ca=None):
    if a_ca is not None and cacl2_M > 0:  # Ca2+ counter-ions: lateral interaction from the C36_Ca run
        a = a_ca
    acid = 10 ** -pH + 10 ** -(14 - pH) + bg_M
    ions = [(+1, 1000 * (nacl_M + acid) + C), (-1, 1000 * (nacl_M + 2 * cacl2_M + acid) + C)]
    if cacl2_M > 0:
        ions.append((+2, 1000 * cacl2_M))

    def sig_d(phid):
        s2 = 2 * EPS * R * T * sum(c * np.expm1(z * phid) for z, c in ions)
        return np.sqrt(max(s2, 0.0)) * np.sign(phid)

    def gam(phi0):
        x = K0 * C * np.exp(-np.clip(phi0, -150, 150)) / gm
        if a == 0.0:
            return gm * x / (1 + x)
        f = lambda th: np.log(th) - np.log1p(-th) - 2 * a * th - np.log(x)
        return gm * brentq(f, 1e-300 if x < 1e-200 else min(x, 0.5) * 1e-6, 1 - 1e-15)

    def resid(phid):
        g = gam(phid)
        q = F * g
        if cq is not None:
            xi = 2 * np.pi * LB_NM ** 2 * g * NAV * 1e-18
            q *= 1 - xi / (xi + cq)
        return sig_d(phid) - (q + native(phid, pH, p, cacl2_M))
    phid = brentq(resid, -20, 25, xtol=1e-12, rtol=1e-12)
    return phid, gam(phid)


def K_cm(v, mode, pH, na_mM=0.0, ca_mM=0.0, ugL=1.0):
    C = ugL * 1e-3 / MW
    return solve_t(pH, pmem(v), nacl_M=na_mM / 1000, cacl2_M=ca_mM / 1000, bg_M=2.5e-6, C=C, K0=v[4] / 100, **mode)[1] / C * 100


def bvK(v, mode, na_M, ca_M, pH, cg):
    """Brusseau & Van Glubt pipeline as in the preprint: model isotherm -> Gibbs -> Szyszkowski fit -> K at 0.1 mg/L (um)"""
    lc = np.log(cg / MW)
    G = np.array([solve_t(pH, pmem(v), nacl_M=na_M, cacl2_M=ca_M, bg_M=2.5e-6, C=np.exp(l), K0=v[4] / 100, **mode)[1] for l in lc])
    gam = -R * T * np.concatenate(([0.0], np.cumsum(0.5 * (G[1:] + G[:-1]) * np.diff(lc)))) * 1e3
    szk = lambda c, g0, b, a: g0 - b * np.log1p(c / a)
    (g0, bb, aa), _ = curve_fit(szk, np.exp(lc), gam, p0=(0.0, max(-gam[-1], 1e-3) / 3, np.exp(lc[len(lc) // 2])),
                                bounds=([-5, 1e-6, 1e-6], [5, 100, 1e4]), maxfev=20000)
    return bb / (R * T * 1e3) / (aa + 0.1 / MW) * 1e6


def a_from_pi(pi_mN, gamma_umol, gm_umol):
    """Frumkin a that gives surface pressure pi at coverage gamma for a given Gm (eq. frumkin)"""
    th, grt = gamma_umol / gm_umol, gm_umol * 1e-6 * R * T * 1e3  # mN/m
    return (-np.log1p(-th) - pi_mN / grt) / th ** 2


assert abs(a_from_pi(19.1, 2.39, 2.63) + 0.65) < 0.05  # recovers the Na+ total-pressure fit
PI_CA36 = 4.2  # mN/m, C36_Ca against C00 (15_simulations/calcium_analysis.md)


def test(only=None):
    P = json.load(open(PJ))
    MODES = {"baseline (registered)": {}, "F-el (Frumkin, MD minus electrostatics)": {"gm": P["F-el"]["Gm_umol"] * 1e-6, "a": P["F-el"]["a"]},
             "F-tot (Frumkin, total MD pressure)": {"gm": P["F-tot"]["Gm_umol"] * 1e-6, "a": P["F-tot"]["a"]},
             "F-tot-free (Frumkin, total MD pressure, Gm free)": {"gm": P["F-tot"]["free_Gm_fit_info"]["Gm_umol"] * 1e-6, "a": P["F-tot"]["free_Gm_fit_info"]["a"]},
             # added 30 Nov after review: F-el with Gm 4 cannot fit (ideal lattice pressure exceeds the residual at C04, C16);
             # its free fit runs to net attraction at the bounds (Gm 2.47, a +1.9). Kept as an attractive bracket, not a fit.
             "F-att (MD minus electrostatics, Gm free: net attraction)": {"gm": P["F-el"]["free_Gm_fit_info"]["Gm_umol"] * 1e-6, "a": P["F-el"]["free_Gm_fit_info"]["a"]},
             "Q (charge correction)": {"cq": P["Q"]["c"]},
             "F-el + Q": {"gm": P["F-el"]["Gm_umol"] * 1e-6, "a": P["F-el"]["a"], "cq": P["Q"]["c"]}}
    # added 1 Dec: calcium-specific lateral interaction from C36_Ca (Na+ fit kept for NaCl and water)
    for tag, src in (("F-tot + Ca", P["F-tot"]), ("F-tot-free + Ca", P["F-tot"]["free_Gm_fit_info"])):
        MODES[tag] = {"gm": src["Gm_umol"] * 1e-6, "a": src["a"], "a_ca": a_from_pi(PI_CA36, 2.39, src["Gm_umol"])}
        say(f"{tag}: Gm {src['Gm_umol']:.2f}, a(Na) {src['a']:.2f}, a(Ca) {MODES[tag]['a_ca']:.2f}")
    if only:
        MODES = {k: v for k, v in MODES.items() if k in only}
    say(f"frozen parameters: F-el Gm {P['F-el']['Gm_umol']:.2f} umol/m2, a {P['F-el']['a']:.2f}; F-tot Gm {P['F-tot']['Gm_umol']:.2f}, a {P['F-tot']['a']:.2f}; Q c {P['Q']['c']:.2f}")
    say(f"registered Langmuir Gm = {GM*1e6:.1f} umol/m2")
    rng = lambda arr: f"{min(arr):.2f}-{max(arr):.2f}"
    obs_ph = {pH: kobs[pH] / kobs[7] for pH in (5, 6, 8)}
    obs_li = {nm: li_k[a] / li_k[b] for nm, a, b in RAT}
    LYU = {1: 0.08, 5: 0.23, 10: 0.56, 100: 0.84}                  # air-water term, 1 mg/L, exploration_findings.md
    BV = {"DI": (0.0, 0.0, 2.3), "0.01 M NaCl": (0.01, 0.0, 17), "0.1 M NaCl": (0.1, 0.0, 87), "0.01 M CaCl2": (0.0, 0.01, 170)}
    for name, mode in MODES.items():
        say(); say("=" * 100); say(name); say("=" * 100)
        mem = list(MEMBERS.values())
        # 1 trace prediction 10/1 mM
        for pH in (7.0, 5.6):
            r = [K_cm(v, mode, pH, 10) / K_cm(v, mode, pH, 1) for v in mem]
            say(f"trace 1 ug/L, 10/1 mM NaCl, pH {pH}: {rng(r)}")
        # 2 Lyu pH series (10 mM NaCl, 1 mg/L), relative to pH 7
        for pH in (5, 6, 8):
            r = [K_cm(v, mode, pH, 10, ugL=1000) / K_cm(v, mode, 7.0, 10, ugL=1000) for v in mem]
            say(f"Lyu 2020 pH {pH}/7: model {rng(r)}  data {obs_ph[pH]:.2f}")
        # 3 Lyu salt series (pH 7 and 5.6, 1 mg/L), relative to 10 mM
        for pH in (7.0, 5.6):
            r = {I: [K_cm(v, mode, pH, I, ugL=1000) / K_cm(v, mode, pH, 10, ugL=1000) for v in mem] for I in (1, 5, 100)}
            say(f"Lyu 2020 salt, pH {pH}, K(I)/K(10 mM): " + "; ".join(f"{I} mM {rng(r[I])} (data {LYU[I]/LYU[10]:.2f})" for I in (1, 5, 100)))
        # 4 Li 2021 six ratios (6.8 ug/L) at pH 5.6 and 7
        for pH in (5.6, 7.0):
            K = {}
            for salt, I in [k for k in LI]:
                na = I if salt == "NaCl" else 0.0
                ca = I / 3 if salt == "CaCl2" else 0.0
                K[(salt, I)] = [K_cm(v, mode, pH, na, ca, ugL=6.8) for v in mem]
            parts, err = [], []
            for nm, a_, b_ in RAT:
                r = np.array(K[a_]) / np.array(K[b_])
                parts.append(f"{nm} {rng(r)} ({obs_li[nm]:.2f})")
                err.append(np.log(np.sqrt(r.min() * r.max()) / obs_li[nm]))
            say(f"Li 2021 pH {pH}: " + "; ".join(parts))
            say(f"   RMS log10 error over 6 ratios: {np.sqrt(np.mean(np.square(err))) / np.log(10):.3f}")
        # 5 Buckley Triton (0.5 mM NaCl), um
        for pH in (5.6, 7.0):
            say(f"Buckley Triton 0.5 mM, pH {pH}: {rng([K_cm(v, mode, pH, 0.5) * 1e4 for v in mem])} um (data 27 +/- 5)")
        # 6 Brusseau & Van Glubt surface-tension coefficients
        vals = {k: [] for k in BV}
        for cg in (np.logspace(np.log10(0.5), 3, 22), np.logspace(-1, np.log10(300), 22)):
            for pH in (5.6, 7.0):
                for v in mem:
                    for k, (na, ca, _) in BV.items():
                        vals[k].append(bvK(v, mode, na, ca, pH, cg))
        for k, (_, _, d) in BV.items():
            say(f"BV2019 {k}: K {rng(vals[k])} um (data {d})")
        for lab, a_, b_ in (("0.1/0.01 M NaCl", "0.1 M NaCl", "0.01 M NaCl"), ("CaCl2/NaCl", "0.01 M CaCl2", "0.01 M NaCl"), ("DI/NaCl", "DI", "0.01 M NaCl")):
            r = np.array(vals[a_]) / np.array(vals[b_])
            say(f"BV2019 ratio {lab}: {rng(r)} (data {BV[a_][2] / BV[b_][2]:.3f})")
        gm = [np.sqrt(min(vals[k]) * max(vals[k])) for k in BV]
        say(f"BV2019 RMS log10 error of absolute K (4 points, geometric mid of range): {np.sqrt(np.mean([np.log10(g / BV[k][2]) ** 2 for g, k in zip(gm, BV)])):.3f}")
    out = "results_md_tuning_ca.txt" if only else "results_md_tuning.txt"
    open(os.path.join(HERE, out), "w", encoding="utf-8").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    {"params": derive, "test": test, "ca": lambda: test(["baseline (registered)", "F-tot (Frumkin, total MD pressure)",
     "F-tot-free (Frumkin, total MD pressure, Gm free)", "F-tot + Ca", "F-tot-free + Ca"])}[sys.argv[1]]()
