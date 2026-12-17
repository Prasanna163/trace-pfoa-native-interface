"""Picture B (Le et al. mass-action counter-ion binding) implemented literally from Le et al. 2022 STOTEN 819 151987,
Eqs. (4)-(6), and checked against their own fit (Fig. 1 parameters).  Variants differ only in where the PFOA activity
coefficient f_s sits and how the Gibbs equation is written:
  'printed'  : Gamma_i = Gmax K_i [S] (f_c C_i)^a_i / (1 + sum K_i f_s [S] (f_c C_i)^a_i)      (their Eq. 4, as printed)
               d gamma = -sum Gamma_i RT dln(f_s S) - sum a_i Gamma_i RT dln(f_c C_i)            (their Eq. 6)
  'v09'      : f_s also in the numerator (the 'Eq. 8 fix' carried into v0.9; Gamma <= Gmax), Gibbs as in 'printed'
  'rca'      : yesterday's reimplementation (f_s in numerator, Gibbs without the activity derivatives)
Usage as a library: pi_curve(variant, na, ca, counter, Cm, T) -> Pi (mN/m).  Run directly: RMSE table vs Le's points.
"""
import os, sys, csv
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.abspath(os.path.join(HERE, "..", "..", "..", "05_findings", "calcium_datasets"))
LE = dict(Gm=2.32e-6, K1=283314.0, a1=0.6832, K2=538264.0, a2=0.3416)
R = 8.314462618


def dav(I, z):
    s = np.sqrt(I); return 10 ** (-0.5 * z * z * (s / (1 + s) - 0.2 * I))


def iso(S, na, ca, counter, variant, P=LE, bg=0.0):
    """returns Gamma_1 (mono), Gamma_2 (di), f_s, f1, f2, cNa, cCa ; S, na, ca in mol/L"""
    cNa = na + (S if counter == "Na" else 0.0) + bg
    cCa = ca + (S / 2 if counter == "Ca" else 0.0)
    cCl = na + 2 * ca + bg
    I = 0.5 * (cNa + 4 * cCa + cCl + S)
    f1, f2 = dav(I, 1), dav(I, 2)
    t1 = P["K1"] * (f1 * cNa) ** P["a1"] if cNa > 0 else 0.0
    t2 = P["K2"] * (f2 * cCa) ** P["a2"] if cCa > 0 else 0.0
    den = 1 + f1 * S * (t1 + t2)
    num = S * (f1 if variant in ("v09", "rca") else 1.0)
    return P["Gm"] * num * t1 / den, P["Gm"] * num * t2 / den, f1, f1, f2, cNa, cCa


def pi_curve(variant, na, ca, counter, Cm, T=293.15, P=LE, bg=0.0):
    Cm = np.atleast_1d(Cm)
    lg = np.unique(np.concatenate((np.linspace(-10, np.log10(Cm.max()) + 0.01, 400), np.log10(Cm))))
    S = 10 ** lg
    rows = [iso(s, na, ca, counter, variant, P, bg) for s in S]
    G1 = np.array([r[0] for r in rows]); G2 = np.array([r[1] for r in rows])
    fs = np.array([r[2] for r in rows]); f1 = np.array([r[3] for r in rows]); f2 = np.array([r[4] for r in rows])
    cNa = np.array([r[5] for r in rows]); cCa = np.array([r[6] for r in rows])
    if variant == "rca":   # yesterday's form: dln S, counter-ion dln c only
        ct = np.where(counter == "Na", P["a1"] * G1 * S / np.maximum(cNa, 1e-30), 0.0) if counter == "Na" else \
            (P["a2"] * G2 * (S / 2) / np.maximum(cCa, 1e-30) if counter == "Ca" else 0.0)
        ig = G1 + G2 + ct
        ln = lg * np.log(10)
        P_ = R * T * (ig[0] + np.concatenate(([0.0], np.cumsum(0.5 * (ig[1:] + ig[:-1]) * np.diff(ln))))) * 1e3
        return np.interp(np.log10(Cm), lg, P_)
    # Eq. 6: dPi = RT [ (G1+G2) dln(fs S) + a1 G1 dln(f1 cNa) + a2 G2 dln(f2 cCa) ]
    x_s = np.log(fs * S)
    x_1 = np.log(np.maximum(f1 * cNa, 1e-300)); x_2 = np.log(np.maximum(f2 * cCa, 1e-300))
    Gt = G1 + G2; A1 = P["a1"] * G1; A2 = P["a2"] * G2
    mid = lambda y: 0.5 * (y[1:] + y[:-1])
    dP = mid(Gt) * np.diff(x_s) + mid(A1) * np.where(cNa[1:] > 0, np.diff(x_1), 0) + mid(A2) * np.where(cCa[1:] > 0, np.diff(x_2), 0)
    P_ = R * T * (Gt[0] * (1 + 0) + np.concatenate(([0.0], np.cumsum(dP)))) * 1e3
    return np.interp(np.log10(Cm), lg, P_)


def le_points():
    rows = list(csv.DictReader(open(os.path.join(DATA, "le2022_fig1_ACE.csv"), encoding="utf-8")))
    out = []
    for key in sorted({(r["panel"], float(r["nacl_M"]), float(r["cacl2_M"])) for r in rows}):
        if key[0] == "E" and key[1] == 0.0:
            continue
        pts = sorted((float(r["pfoa_M"]), float(r["gamma_mN_m"])) for r in rows if (r["panel"], float(r["nacl_M"]), float(r["cacl2_M"])) == key)
        C = np.array([p[0] for p in pts]); g = np.array([p[1] for p in pts])
        out.append((key, "Ca" if key[0] == "C" else "Na", C, g))
    return out


def g0_fit(Pm, g):
    """lab gamma0 chosen as Le would (the zero-PFOA intercept): least squares offset, i.e. gamma = g0 - Pi"""
    return float(np.mean(g + Pm))


if __name__ == "__main__":
    for variant in ("rca", "v09", "printed"):
        tot = []
        print(f"\n=== variant {variant}")
        for (pan, na, ca), counter, C, g in le_points():
            Pm = pi_curve(variant, na, ca, counter, C)
            g0a = float(np.mean(g[C <= 1.01e-6]))            # yesterday's convention: mean of points <= 1 uM
            g0b = g0_fit(Pm, g)                               # free intercept (one per curve)
            r_a = np.sqrt(np.mean((g0a - Pm - g) ** 2)); r_b = np.sqrt(np.mean((g0b - Pm - g) ** 2))
            tot.append(((g0a - Pm - g) ** 2, (g0b - Pm - g) ** 2))
            print(f"  {pan} NaCl {na*1000:5g} mM CaCl2 {ca*1000:5g} mM  RMSE {r_a:5.2f} (g0 = low-C mean {g0a:.2f})  {r_b:5.2f} (g0 free {g0b:.2f})")
        print(f"  all: RMSE {np.sqrt(np.mean(np.concatenate([t[0] for t in tot]))):.2f} / {np.sqrt(np.mean(np.concatenate([t[1] for t in tot]))):.2f} mN/m"
              "  (Le et al.: 0.930 for A-C, 0.975 for E)")
