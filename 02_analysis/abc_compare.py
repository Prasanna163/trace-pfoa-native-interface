"""
Parameter-penalised comparison of pictures A, B and C on the same PFOA data.

Each picture gets exactly one parameter fitted to PFOA data (a scale: K0 for A and C, the prefactor for B), always on
Lyu & Brusseau's six transport points (DATA in regulated_interface.py). Everything else is fixed before any PFOA data:
  A  self-charging only (no native charge)
  B  Le et al. 2021 mass action, published exponent alpha = 0.654 (Le 2022 mixture constants for calcium)
  C  registered ensemble E1-E4 (native interface calibrated on bubble zeta only)
Scores: AICc on the six fitted points; out of sample, the Lyu pH series (3 ratios) and Li 2021 (6 ratios, pH 5.6 and 7),
as chi2 with 0.08 log10 units per ratio (as in the preprint) and RMS log10 error.
Run: python abc_compare.py -> results_abc_compare.txt
"""
import os
import numpy as np
from scipy.optimize import minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


REG = {"C E1": (0.0188, 9.40, 0.12, 3.51), "C E2": (0.0281, 8.74, -0.47, 3.07),
       "C E3": (0.0395, 7.80, -0.38, 2.81), "C E4": (0.0238, 8.52, 0.49, 3.35)}
pm = lambda v: {"Ns": v[0] / 6.022e5, "Koh": 10 ** v[1], "Kh": 10 ** v[2], "Kca": 10 ** v[3], "m": 1.0, "CS": np.inf}
P_A = {"Ns": 1e-30, "Koh": 1.0, "Kh": 1.0, "Kca": 1.0, "m": 1.0, "CS": np.inf}    # no native sites


def B_shape(na_M, ca_M, C):
    """Le 2021 / 2022 mass action, K_i up to a prefactor (activity coefficients as in test_new_literature.py)"""
    S = C / 1000
    if ca_M == 0.0:
        I = na_M + S; f1 = 10 ** (-0.5 * (np.sqrt(I) / (1 + np.sqrt(I)) - 0.2 * I))
        return (f1 * (na_M + S)) ** 0.654
    I = 3 * ca_M + S; sI = np.sqrt(I)
    f2 = 10 ** (-0.5 * 4 * (sI / (1 + sI) - 0.2 * I)); f1 = 10 ** (-0.5 * (sI / (1 + sI) - 0.2 * I))
    return (283314 * (f1 * S) ** 0.6832 + 538264 * (f2 * ca_M) ** 0.3416) / 283314


def K_model(pic, pH, na_M, ca_M, C, scale):
    if pic == "B":
        return scale * B_shape(na_M, ca_M, C)
    p = P_A if pic == "A" else pm(REG[pic])
    return solve(pH, p, nacl_M=na_M, cacl2_M=ca_M, bg_M=2.5e-6, C=C, K0=scale)[2] / C * 100


assert abs(B_shape(0.01, 0.0, 1e-6) / B_shape(0.001, 0.0, 1e-6) - 4.31) < 0.05  # preprint: B gives 4.3 for 10/1 mM


def fit_scale(pic):
    f = lambda ls: sum(((np.log10(K_model(pic, 7.0, s / 1000, 0.0, c / MW, 10 ** ls)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA)
    r = minimize_scalar(f, bounds=(-9, 2), method="bounded")
    return 10 ** r.x, r.fun


obs_ph = [kobs[pH] / kobs[7] for pH in (5, 6, 8)]
obs_li = [li_k[a] / li_k[b] for _, a, b in RAT]
rows = {}
for pic in ["A", "B", "C E1", "C E2", "C E3", "C E4"]:
    sc, c2 = fit_scale(pic)
    K = lambda pH, na, ca, C: K_model(pic, pH, na, ca, C, sc)
    ph = [K(pH, 0.01, 0, 1.0 / MW) / K(7.0, 0.01, 0, 1.0 / MW) for pH in (5, 6, 8)]
    li = {}
    for pHli in (5.6, 7.0):
        kk = {k: K(pHli, k[1] / 1000 if k[0] == "NaCl" else 0.0, k[1] / 3000 if k[0] == "CaCl2" else 0.0, 6.8e-3 / MW) for k in LI}
        li[pHli] = [kk[a] / kk[b] for _, a, b in RAT]
    rows[pic] = dict(scale=sc, c2=c2, aicc=aicc(c2, 1), ph=ph, li=li)


def chi(pred, obs, sd=0.08):
    return float(sum(((np.log10(p) - np.log10(o)) / sd) ** 2 for p, o in zip(pred, obs)))


def rms(pred, obs):
    return float(np.sqrt(np.mean([(np.log10(p) - np.log10(o)) ** 2 for p, o in zip(pred, obs)])))


say("Each picture: one parameter fitted to Lyu's six transport points; everything else fixed in advance.")
say(f"{'picture':8s}{'AICc (fit)':>11s}{'pH chi2':>9s}{'pH rms':>8s}{'Li chi2 5.6':>12s}{'Li chi2 7':>10s}{'Li NaCl chi2 5.6':>17s}{'Li NaCl chi2 7':>15s}"
    f"{'out-of-sample rms (pH + Li 5.6)':>32s}{'(pH + Li 7)':>12s}")
for pic, r in rows.items():
    o56 = rms(r["ph"] + r["li"][5.6], obs_ph + obs_li); o7 = rms(r["ph"] + r["li"][7.0], obs_ph + obs_li)
    say(f"{pic:8s}{r['aicc']:11.1f}{chi(r['ph'], obs_ph):9.1f}{rms(r['ph'], obs_ph):8.3f}{chi(r['li'][5.6], obs_li):12.1f}{chi(r['li'][7.0], obs_li):10.1f}"
        f"{chi(r['li'][5.6][:2], obs_li[:2]):17.1f}{chi(r['li'][7.0][:2], obs_li[:2]):15.1f}{o56:32.3f}{o7:12.3f}")
say()
say("Predicted ratios (observed in brackets):")
say("  pH 5/7, 6/7, 8/7: " + ", ".join(f"{o:.2f}" for o in obs_ph))
for pic, r in rows.items():
    say(f"  {pic:6s} pH " + ", ".join(f"{v:.2f}" for v in r["ph"]) + " | Li pH 5.6 " + ", ".join(f"{v:.2f}" for v in r["li"][5.6])
        + " | Li pH 7 " + ", ".join(f"{v:.2f}" for v in r["li"][7.0]))
say("  Li observed " + ", ".join(f"{n} {o:.2f}" for (n, _, _), o in zip(RAT, obs_li)))
say()
say("Parameters: A 1 (K0) on PFOA data; B 1 here (prefactor) on PFOA data plus Gmax, K, alpha published by Le et al. from")
say("their own PFAS tension data; C 1 (K0) on PFOA data plus 4 site constants per member fitted to bubble zeta only.")
open(os.path.join(HERE, "results_abc_compare.txt"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
