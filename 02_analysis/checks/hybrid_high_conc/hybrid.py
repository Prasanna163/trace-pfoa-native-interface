"""Hybrid high-concentration test (17 Dec 2026).  Nothing is fitted to a target.

Trace part: C-OH (v0.9 calculator via fix_combinations/coh_q.py), two bases
   registered : Gamma_m 4, a 0, K_h 0             (v0.9 as registered)
   minimal    : Gamma_m 2.47, a +1.9 (v0.6 MD), K_h 15 /M (Ca acetate)   (fix_combinations minimal model)
   K0 per member as refitted on Lyu in fix_combinations (combos_results.json); NOT refitted here.
High-concentration part X:
   B   : Le et al. 2022 mass action, printed Eq. 4/6, published constants (Gmax 2.32, K1 283314, a1 0.6832,
         K2 538264, a2 0.3416); coverage theta_X = x/(1+x), x = f1 S (K1 (f1 cNa)^a1 + K2 (f2 cCa)^a2)
   BRU : Brusseau's Szyszkowski-Langmuir description, gamma = g0 [1 - B ln(1 + C/A)], theta_X = C/(C+A)
         DI water: A = 542 mg/L, B = 0.2 (aggregated Na-PFOA fit of nine studies; Brusseau 2019 Water Res 152:148, Fig. 2)
         any added salt: A lowered by the electrolyte-vs-DI intercept shift of the a-Vm QSPR, 10^(6.3-7.0) = 0.20
         (Brusseau & Van Glubt 2021 Chemosphere 281:130829, Fig. 8), B unchanged; no ionic-strength or Ca dependence
         beyond that, as in the source ("minimal impact" of ionic strength).
Blend (the switch comes from coverage, no new constant):
   dPi_hyb = (1 - theta_X) dPi_C + theta_X dPi_X     <=>  Gamma_hyb = (1 - theta_X) Gamma_C + theta_X Gamma_X
   so the hybrid obeys the Gibbs equation of its blended isotherm; theta_X -> 0 at trace, so trace K_i -> C-OH.
Outputs hybrid_results.json, then summarise in report.
"""
import os, sys, json
import numpy as np
from multiprocessing import Pool

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(os.path.dirname(HERE), "fix_combinations")
sys.path.insert(0, FIX)
os.chdir(FIX)
import combos as CB  # noqa: E402

M = CB.M
state, curve, COND, c_at_pi, MEMBERS = CB.state, CB.curve, CB.COND, CB.c_at_pi, CB.MEMBERS
MW = CB.MW
LE = CB.LEM["LE"]; dav = CB.LEM["dav"]
BASES = {"registered": dict(Gm=4e-6, a=0.0, Kh=0.0, src="none"),
         "minimal": dict(Gm=2.47e-6, a=1.9, Kh=15.0, src="v06")}
RES = json.load(open(os.path.join(FIX, "combos_results.json")))


def K0_of(base, mn):
    b = BASES[base]
    for d in RES:
        if d["picture"] == "C-OH" and d["attraction"] == b["src"] and float(d["Kh"]) == b["Kh"] and d["member"] == mn:
            return d["K0_cm"]
    raise KeyError((base, mn))


def kw_of(base):
    b = BASES[base]
    return dict(Gm=b["Gm"], a_na=b["a"], a_ca=None, Kh=b["Kh"], prot="intrinsic", Qc=0.0, KNa=0.0)


# ---------------------------------------------------------------- high-concentration parts (S, na, ca in mol/L)
def theta_B(S, na, ca, counter):
    cNa = na + (S if counter == "Na" else 0.0)
    cCa = ca + (S / 2 if counter == "Ca" else 0.0)
    I = 0.5 * (cNa + 4 * cCa + na + 2 * ca + S)
    f1, f2 = dav(I, 1), dav(I, 2)
    t1 = LE["K1"] * (f1 * cNa) ** LE["a1"] if cNa > 0 else 0.0
    t2 = LE["K2"] * (f2 * cCa) ** LE["a2"] if cCa > 0 else 0.0
    x = f1 * S * (t1 + t2)
    return x / (1 + x)


BRU_DI = dict(A=542.0, B=0.2)
BRU_EL = dict(A=542.0 * 10 ** (6.3 - 7.0), B=0.2)


def bru(na, ca):
    return BRU_DI if (na == 0 and ca == 0) else BRU_EL


def pi_bru(C, na, ca, g0):
    p = bru(na, ca); cmg = C * MW * 1000
    return g0 * p["B"] * np.log1p(cmg / p["A"])


def theta_bru(C, na, ca):
    p = bru(na, ca); cmg = C * MW * 1000
    return cmg / (cmg + p["A"])


def hybrid_pi(Cf, PiC, PiX, w):
    wm = 0.5 * (w[1:] + w[:-1])
    d = (1 - wm) * np.diff(PiC) + wm * np.diff(PiX)
    return PiC[0] + np.concatenate(([0.0], np.cumsum(d)))


# ---------------------------------------------------------------- one job: (base, member)
def job(args):
    base, mn = args
    kw = kw_of(base)
    v = (*MEMBERS[mn][:4], K0_of(base, mn))
    out = dict(base=base, member=mn, K0=v[4], tension={}, trace={})
    for c in COND:
        ds, lab, na, ca, counter, pH, Cm, gam, g0, kind = c
        pH = pH or 6.0
        g0 = CB.g0_of(c)
        Cf = np.logspace(-10, np.log10(Cm.max()) + 0.3, 160)
        if kind == "point":
            Cf = np.unique(np.concatenate((Cf, Cm)))
        PiC = curve(v, na, ca, counter, pH, Cf, kw)
        # physical crossover: adsorbed PFAS charge equals the native (OH) charge -> hard switch above it
        st = [state(v, na, ca, cc * 1000, counter, pH, **kw) for cc in Cf]
        wS = np.array([1.0 if s_["G"] >= s_["nOH"] else 0.0 for s_ in st])
        rec_cstar = float(Cf[np.argmax(wS > 0)] * MW * 1000) if wS.any() else None
        rec = dict(kind=kind, ds=ds)
        meas = float(g0 - gam[0]) if kind == "point" else float(c_at_pi(Cm, g0 - gam, 10.0))
        rec["meas"] = meas
        models = {"C": PiC}
        wB = None
        # B (not defined for the free acid without salt)
        if not (counter == "H" and na == 0 and ca == 0):
            cnt = "none" if counter == "H" else counter
            PiB = CB.b_curve(na, ca, cnt, Cf, 0.0, True)
            wB = np.array([theta_B(s, na, ca, cnt) for s in Cf])
            models["B"] = PiB
            models["C+B"] = hybrid_pi(Cf, PiC, PiB, wB)
            models["C|B"] = hybrid_pi(Cf, PiC, PiB, wS)
        PiR = pi_bru(Cf, na, ca, g0)
        wR = theta_bru(Cf, na, ca)
        models["BRU"] = PiR
        models["C+BRU"] = hybrid_pi(Cf, PiC, PiR, wR)
        models["C|BRU"] = hybrid_pi(Cf, PiC, PiR, wS)
        rec["Cstar_mgL"] = rec_cstar
        rec["w_at_pi10"] = {}
        for name, P in models.items():
            if kind == "point":
                rec[name] = float(np.interp(np.log10(Cm[0]), np.log10(Cf), P))
            else:
                l10 = c_at_pi(Cf, P, 10.0)
                rec[name] = None if np.isnan(l10) else float(l10)
        if kind != "point":
            for name, w in (("C+B", wB), ("C+BRU", wR)):
                if w is not None and name in models and rec.get(name) is not None:
                    rec["w_at_pi10"][name] = float(np.interp(rec[name], np.log10(Cf), w))
        out["tension"][lab] = rec
    # trace: hybrid K_i = (1 - w) Gamma_C/C + w Gamma_X/C ; compare with C-OH at the trace test points
    def Ktr_C(cmg, na_mM, pH, ca_M=0.0):
        C = cmg / MW
        return state(v, na_mM / 1000, ca_M, C, "Na", pH, **kw)["G"] / C * 100

    def Kx_B(cmg, na_mM, ca_M=0.0):
        S = cmg / MW / 1000; na = na_mM / 1000
        cNa = na + S; I = 0.5 * (cNa + 4 * ca_M + na + 2 * ca_M + S)
        f1, f2 = dav(I, 1), dav(I, 2)
        t = LE["K1"] * (f1 * cNa) ** LE["a1"] + (LE["K2"] * (f2 * ca_M) ** LE["a2"] if ca_M > 0 else 0.0)
        x = f1 * S * t
        G = LE["Gm"] * S * t / (1 + x)              # mol/m2, printed Eq. 4
        return G / (S * 1000) * 100, x / (1 + x)     # cm, theta

    pts = {"Lyu 1 mg/L 10 mM": (1.0, 10.0, 7.0, 0.0), "Lyu 0.01 mg/L 10 mM": (0.01, 10.0, 7.0, 0.0),
           "Lyu 1 mg/L 100 mM": (1.0, 100.0, 7.0, 0.0), "Li 6.8 ug/L 30 mM NaCl": (6.8e-3, 30.0, 5.6, 0.0),
           "Li 6.8 ug/L 10 mM CaCl2": (6.8e-3, 0.0, 5.6, 0.01 / 3), "Table2 1 ug/L 100 mM": (1e-3, 100.0, 7.0, 0.0),
           "Rong 1 ug/L 10 mM CaCl2": (1e-3, 0.0, 5.0, 0.01)}
    for k, (cmg, na_mM, pH, ca_M) in pts.items():
        kc = Ktr_C(cmg, na_mM, pH, ca_M)
        kb, wb = Kx_B(cmg, na_mM, ca_M)
        p = bru(na_mM, ca_M); wr = cmg / (cmg + p["A"])
        out["trace"][k] = dict(C=kc, hybB_over_C=((1 - wb) * kc + wb * kb) / kc, wB=wb, wBRU=wr)
    # Lyu chi2 with the hybrid (C+B), K0 not refitted
    chi = 0.0; chiC = 0.0
    for cmg, s, kobs, sd in CB.LYU:
        kc = Ktr_C(cmg, s, 7.0); kb, wb = Kx_B(cmg, s)
        kh = (1 - wb) * kc + wb * kb
        chi += ((np.log10(kh) - np.log10(kobs)) / sd) ** 2; chiC += ((np.log10(kc) - np.log10(kobs)) / sd) ** 2
    out["lyu_chi2"] = dict(C=chiC, hybB=chi)
    return out


if __name__ == "__main__":
    jobs = [(b, mn) for b in BASES for mn in MEMBERS]
    with Pool(6) as p:
        res = p.map(job, jobs)
    json.dump(res, open(os.path.join(HERE, "hybrid_results.json"), "w"), indent=1, default=float)
    print("done", len(res))
