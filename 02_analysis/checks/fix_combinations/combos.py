"""
Every combination of the fixes, against every dataset (17 Dec 2026).  Nothing is fitted to a target ratio.

Axes
  attraction (Frumkin lateral term, the same for Na+, Ca2+ and H+ counter-ions):
     none   : registered v0.9 lattice, Gamma_m 4 umol/m2, a = 0
     v06    : v0.6-v0.8 'F-att' from our MD (charged monolayers, mean-field P_el subtracted): Gamma_m 2.47, a = +1.9
              (note: a = 1.9 was the upper bound of that fit)
     md_eos : neutral-PFOA MD equation of state (runs N09-N49), read from md_eos_fit.json when it exists
     lowpH  : one a fitted to free-acid tension data (lowpH_fit.py; not a target), Gamma_m 2.47, per member
  Ca head binding K_h (Ca2+ on an adsorbed PFOA head, paired head carries +1): 0, 15 /M (Ca acetate log K1 1.18),
     50 /M (upper end of the MD pairing estimate, v0.9 SI S13: 40-50 /M)
  picture: C-OH (members E1-E4, v0.9 calculator) and B (Le et al. 2022 mass action, printed Eq. 4-6, which reproduces
     their own fit; le_massaction.py).  For B the Ca axis is B's own fitted Ca term (K2, alpha2: off / on); K_h does not
     apply.  B is not defined for the free acid without salt (no counter-ion term for H+).
K0 for C-OH is refitted per member and per attraction source on Lyu's six transport points, exactly as registered
(at trace the Frumkin term is small but not zero at 1 mg/L).  Protonation: pKa_s 2.2 on the local pH ('intrinsic').

Tests
  tension curves (Le A/C/E, Alraigi DI/NaCl/CaCl2): shift = model lgC10 - measured (log10 C at Pi = 10 mN/m)
  Zhou single points: Pi at 0.4 mM, ratio model/measured
  Rong 2026 same-method ratio (Szyszkowski Kai at 2.5 uM, Ca/Na 10 mM) 4.94; Rong columns Ca/Na ~1 (trace, pH 5)
  Li 2021 six ratios (chi2, 0.08 log), Lyu pH ratios, 'nine unseen' (rms log10 error over 3 pH + 6 Li ratios)
  Table 2 trace contrasts at 1 ug/L
Usage: python combos.py [cohonly|bonly]  -> combos_results.json (merged with any existing)
"""
import os
import sys
import json
import runpy
import numpy as np
from scipy.optimize import minimize_scalar, curve_fit

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from coh_q import Mq as M   # same solver; adds the optional MD charge correction Q
state, curve, COND, c_at_pi, MEMBERS = M["state"], M["curve"], M["COND"], M["c_at_pi"], M["MEMBERS"]
R, T, MW = M["R"], M["T"], M["g"]["MW"]
LEM = runpy.run_path(os.path.join(HERE, "le_massaction.py"), run_name="lib")
OUTJ = os.path.join(HERE, "combos_results.json")

# ------------------------------------------------------------------ data used at trace
LYU = [(1.0, 10.0, 0.0021, 0.05), (0.1, 10.0, 0.0027, 0.05), (0.01, 10.0, 0.0040, 0.05),
       (1.0, 1.0, 0.0021 * 0.08 / 0.56, 0.30), (1.0, 5.0, 0.0021 * 0.23 / 0.56, 0.10), (1.0, 100.0, 0.0021 * 0.84 / 0.56, 0.05)]
PHT = [(5, 0.63, 0.74), (6, 0.47, 0.78), (7, 0.48, 0.76), (8, 0.42, 0.77)]
kobs = {pH: aw * sw / (1 - sw) for pH, aw, sw in PHT}
LI = {("NaCl", 1.5): (2.12, 1.03), ("NaCl", 10): (3.66, 1.06), ("NaCl", 30): (4.36, 1.03),
      ("CaCl2", 1.5): (3.55, 1.08), ("CaCl2", 10): (4.09, 1.12), ("CaCl2", 30): (4.73, 1.14)}
SWL = 0.64
AI = (1.64 - 1 - 0.03 / SWL) / 0.00193
lik = {k: (ru - 1 - (rs - 1) / SWL) / AI for k, (ru, rs) in LI.items()}
RAT = [("NaCl 10/1.5", ("NaCl", 10), ("NaCl", 1.5)), ("NaCl 30/1.5", ("NaCl", 30), ("NaCl", 1.5)),
       ("CaCl2 30/1.5", ("CaCl2", 30), ("CaCl2", 1.5)), ("Ca/Na 1.5", ("CaCl2", 1.5), ("NaCl", 1.5)),
       ("Ca/Na 10", ("CaCl2", 10), ("NaCl", 10)), ("Ca/Na 30", ("CaCl2", 30), ("NaCl", 30))]
LI_MEAS = [lik[a] / lik[b] for _, a, b in RAT]
PH_MEAS = [kobs[5] / kobs[7], kobs[6] / kobs[7], kobs[8] / kobs[7]]
RONG_CG = np.concatenate(([0.1], np.logspace(np.log10(0.35), 1, 30)))       # Rong's tension points, mg/L

# ------------------------------------------------------------------ axes
def attraction_sources():
    src = {"none": dict(Gm=4e-6, a=0.0), "v06": dict(Gm=2.47e-6, a=1.9)}
    lp = json.load(open(os.path.join(HERE, "lowpH_a.json")))
    src["lowpH"] = dict(Gm=lp["Gm"], a=lp["a_by_member"])
    fn = os.path.join(HERE, "md_eos_fit.json")
    if os.path.exists(fn):
        md = json.load(open(fn))
        src["md_eos"] = dict(Gm=md["Gm"], a=md["a"])
    return src


KH = (0.0, 15.0, 50.0)


def a_of(src, mn):
    return src["a"][mn] if isinstance(src["a"], dict) else src["a"]


def g0_of(c):
    ds, lab, na, ca, counter, pH, Cm, gam, g0, kind = c
    return g0 if g0 else float(np.mean(gam[Cm <= 1.01e-6]))


def szk(c, g0, a, b):
    return g0 * (1 - a * np.log1p(c / b))


def rong_K(cmg, gam):
    (g0, a, b), _ = curve_fit(szk, cmg, gam, p0=(72.0, 0.1, 10.0), bounds=([60, 1e-6, 1e-4], [80, 5, 1e6]), maxfev=40000)
    cs = 2.5e-3 * MW
    return g0 * 1e-3 * a * cs / (R * T * (b + cs)) / 2.5e-3 * 100


# ------------------------------------------------------------------ C-OH job
def job_coh(args):
    srcname, src, Kh, mn = args[:4]
    natag = args[4] if len(args) > 4 else ""
    v0 = MEMBERS[mn]
    a = a_of(src, mn)
    kw = dict(Gm=src["Gm"], a_na=a, a_ca=None, Kh=Kh, prot="intrinsic",
              Qc=11.0 if natag == "Q" else 0.0, KNa=0.82 if natag == "KNa" else 0.0)
    if natag:
        srcname = f"{srcname}+{natag}"

    def Ktr(v, cmg, na_mM, pH, ca_M=0.0):
        C = cmg / MW                                     # mol/m3
        return state(v, na_mM / 1000, ca_M, C, "Na", pH, **kw)["G"] / C * 100

    # K0 refit on Lyu (pH 7, NaCl only; K_h irrelevant)
    def lyu_cost(lk):
        v = (*v0[:4], 10 ** lk)
        return sum(((np.log10(Ktr(v, c, s, 7.0)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in LYU)
    r = minimize_scalar(lyu_cost, bounds=(np.log10(v0[4]) - 0.5, np.log10(v0[4]) + 0.5), method="bounded", options=dict(xatol=1e-4))
    v = (*v0[:4], 10 ** r.x)
    out = dict(picture="C-OH", attraction=srcname, Kh=Kh, member=mn, a=a, Gm=src["Gm"], K0_cm=v[4], lyu_chi2=float(r.fun),
               aicc=float(r.fun + 2 + 4 / 4))
    # Lyu pH ratios (10 mM NaCl, 1 mg/L)
    kp = {pH: Ktr(v, 1.0, 10.0, pH) for pH in (5, 6, 7, 8)}
    ph = [kp[5] / kp[7], kp[6] / kp[7], kp[8] / kp[7]]
    # Li 2021 (pH 5.6, 6.8 ug/L)
    K = {}
    for salt, I in LI:
        na, ca = (I, 0.0) if salt == "NaCl" else (0.0, I / 3000)
        K[(salt, I)] = Ktr(v, 6.8e-3, na, 5.6, ca)
    li = [K[x] / K[y] for _, x, y in RAT]
    chi2 = sum(((np.log10(m) - np.log10(o)) / 0.08) ** 2 for m, o in zip(li, LI_MEAS))
    nine = float(np.sqrt(np.mean([(np.log10(m) - np.log10(o)) ** 2 for m, o in zip(ph + li, PH_MEAS + LI_MEAS)])))
    out.update(ph=ph, li=li, li_chi2=chi2, nine_rms_log=nine)
    # Table 2 contrasts at 1 ug/L
    t2 = {}
    for pH in (7.0, 5.6):
        k1, k10, k100 = (Ktr(v, 1e-3, s, pH) for s in (1, 10, 100))
        t2[f"pH{pH} 10/1"] = k10 / k1
        t2[f"pH{pH} 100/1"] = k100 / k1
    t2["Ca/Na equal I 1 mM pH7"] = Ktr(v, 1e-3, 0.0, 7.0, 1e-3 / 3) / Ktr(v, 1e-3, 1.0, 7.0)
    t2["K(100mM)/K0 pH7"] = Ktr(v, 1e-3, 100, 7.0) / (v[4] * 1)
    out["table2"] = t2
    # Rong columns (trace 1 ug/L, pH 5, 10 mM NaCl vs 10 mM CaCl2) and Rong tension pipeline
    out["rong_col"] = Ktr(v, 1e-3, 0.0, 5.0, 0.01) / Ktr(v, 1e-3, 10.0, 5.0)
    Cm = RONG_CG / MW / 1000
    gn = 72.0 - curve(v, 0.01, 0.0, "Na", 5.0, Cm, kw)
    gc = 72.0 - curve(v, 0.0, 0.01, "Na", 5.0, Cm, kw)
    out["rong_szk"] = rong_K(RONG_CG, gc) / rong_K(RONG_CG, gn)
    out["rong_direct"] = state(v, 0.0, 0.01, 2.5e-3, "Na", 5.0, **kw)["G"] / state(v, 0.01, 0.0, 2.5e-3, "Na", 5.0, **kw)["G"]
    # tension sets
    ten = {}
    for c in COND:
        ds, lab, na, ca, counter, pH, Cm, gam, g0, kind = c
        pH = pH or 6.0
        g0 = g0_of(c)
        if kind == "point":
            P = curve(v, na, ca, counter, pH, Cm, kw)[0]
            ten[lab] = dict(kind="point", meas=float(g0 - gam[0]), model=float(P))
        else:
            Cf = np.logspace(-8, np.log10(Cm.max()) + 0.3, 70)
            Pf = curve(v, na, ca, counter, pH, Cf, kw)
            Pm = np.interp(np.log10(Cm), np.log10(Cf), Pf)
            md = c_at_pi(Cm, g0 - gam, 10.0)
            l10 = c_at_pi(Cf, Pf, 10.0)
            ten[lab] = dict(kind="curve", meas=float(md), model=None if np.isnan(l10) else float(l10),
                            rmse=float(np.sqrt(np.mean((Pm - (g0 - gam)) ** 2))))
    out["tension"] = ten
    return out


# ------------------------------------------------------------------ B job
def b_iso(S, na, ca, counter, a, Ca_on, P=LEM["LE"]):
    G1, G2, fs, f1, f2, cNa, cCa = LEM["iso"](S, na, ca if Ca_on else 0.0, counter if (Ca_on or counter != "Ca") else "Ca", "printed", P)
    return G1, G2, fs, f1, f2, cNa, cCa


def b_curve(na, ca, counter, Cm, a, Ca_on, T_=293.15):
    """B with an optional Frumkin term on the total coverage: Gamma = (Gmax/f_s) theta(x, a), x = f_s S sum K (f c)^alpha"""
    P = dict(LEM["LE"]) if Ca_on else dict(LEM["LE"], K2=0.0)
    Cm = np.atleast_1d(Cm)
    lg = np.unique(np.concatenate((np.linspace(-10, np.log10(Cm.max()) + 0.01, 300), np.log10(Cm))))
    S = 10 ** lg
    G1 = []; G2 = []; xs = []; x1 = []; x2 = []
    for s in S:
        cNa = na + (s if counter == "Na" else 0.0)
        cCa = (ca if Ca_on else 0.0) + (s / 2 if counter == "Ca" else 0.0)
        cCl = na + 2 * ca
        I = 0.5 * (cNa + 4 * (ca + (s / 2 if counter == "Ca" else 0.0)) + cCl + s)
        f1, f2 = LEM["dav"](I, 1), LEM["dav"](I, 2)
        t1 = P["K1"] * (f1 * cNa) ** P["a1"] if cNa > 0 else 0.0
        t2 = P["K2"] * (f2 * cCa) ** P["a2"] if cCa > 0 else 0.0
        x = f1 * s * (t1 + t2)
        th = M["theta_of"](x, a) if x > 0 else 0.0
        Gt = P["Gm"] / f1 * th
        G1.append(Gt * t1 / (t1 + t2) if t1 + t2 > 0 else 0.0); G2.append(Gt * t2 / (t1 + t2) if t1 + t2 > 0 else 0.0)
        xs.append(np.log(f1 * s)); x1.append(np.log(max(f1 * cNa, 1e-300))); x2.append(np.log(max(f2 * cCa, 1e-300)))
    G1, G2, xs, x1, x2 = map(np.array, (G1, G2, xs, x1, x2))
    mid = lambda y: 0.5 * (y[1:] + y[:-1])
    dP = mid(G1 + G2) * np.diff(xs) + P["a1"] * mid(G1) * np.diff(x1) + P["a2"] * mid(G2) * np.diff(x2)
    Pi = R * T_ * np.concatenate(([0.0], np.cumsum(dP))) * 1e3
    return np.interp(np.log10(Cm), lg, Pi)


def b_trace(na, ca, Ca_on, S=1e-9):
    P = dict(LEM["LE"]) if Ca_on else dict(LEM["LE"], K2=0.0)
    cNa = na + 2.5e-6; cCa = ca if Ca_on else 0.0
    I = 0.5 * (cNa + 4 * ca + na + 2 * ca + 2.5e-6)
    f1, f2 = LEM["dav"](I, 1), LEM["dav"](I, 2)
    return P["K1"] * (f1 * cNa) ** P["a1"] + (P["K2"] * (f2 * cCa) ** P["a2"] if cCa > 0 else 0.0)   # Kiw-0 / Gmax


def job_b(args):
    srcname, src, Ca_on = args
    a = a_of(src, "E4 all labs")
    out = dict(picture="B", attraction=srcname, Kh="B K2 on" if Ca_on else "B K2 off", member="B (Le 2022 constants)", a=a)
    K = {}
    for salt, I in LI:
        na, ca = (I / 1000, 0.0) if salt == "NaCl" else (0.0, I / 3000)
        K[(salt, I)] = b_trace(na, ca, Ca_on)
    li = [K[x] / K[y] for _, x, y in RAT]
    ph = [1.0, 1.0, 1.0]
    out.update(ph=ph, li=li, li_chi2=sum(((np.log10(m) - np.log10(o)) / 0.08) ** 2 for m, o in zip(li, LI_MEAS)),
               nine_rms_log=float(np.sqrt(np.mean([(np.log10(m) - np.log10(o)) ** 2 for m, o in zip(ph + li, PH_MEAS + LI_MEAS)]))))
    t2 = {}
    for pH in (7.0, 5.6):
        t2[f"pH{pH} 10/1"] = b_trace(0.01, 0, Ca_on) / b_trace(0.001, 0, Ca_on)
        t2[f"pH{pH} 100/1"] = b_trace(0.1, 0, Ca_on) / b_trace(0.001, 0, Ca_on)
    t2["Ca/Na equal I 1 mM pH7"] = b_trace(0.0, 1e-3 / 3, Ca_on) / b_trace(0.001, 0, Ca_on)
    out["table2"] = t2
    out["rong_col"] = b_trace(0.0, 0.01, Ca_on) / b_trace(0.01, 0.0, Ca_on)
    Cm = RONG_CG / MW / 1000
    gn = 72.0 - b_curve(0.01, 0.0, "Na", Cm, a, Ca_on)
    gc = 72.0 - b_curve(0.0, 0.01, "Na", Cm, a, Ca_on)
    out["rong_szk"] = rong_K(RONG_CG, gc) / rong_K(RONG_CG, gn)
    ten = {}
    for c in COND:
        ds, lab, na, ca, counter, pH, Cm, gam, g0, kind = c
        g0 = g0_of(c)
        if counter == "H" and na == 0 and ca == 0:
            ten[lab] = dict(kind="na_B"); continue
        cnt = "none" if counter == "H" else counter
        if kind == "point":
            ten[lab] = dict(kind="point", meas=float(g0 - gam[0]), model=float(b_curve(na, ca, cnt, Cm, a, Ca_on)[0]))
        else:
            Cf = np.logspace(-8, np.log10(Cm.max()) + 0.3, 120)
            Pf = b_curve(na, ca, cnt, Cf, a, Ca_on)
            Pm = np.interp(np.log10(Cm), np.log10(Cf), Pf)
            l10 = c_at_pi(Cf, Pf, 10.0)
            ten[lab] = dict(kind="curve", meas=float(c_at_pi(Cm, g0 - gam, 10.0)), model=None if np.isnan(l10) else float(l10),
                            rmse=float(np.sqrt(np.mean((Pm - (g0 - gam)) ** 2))), fit_not_test=(ds == "Le2022"))
    out["tension"] = ten
    return out


if __name__ == "__main__":
    from multiprocessing import Pool
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    only = sys.argv[2].split(",") if len(sys.argv) > 2 else None
    S = attraction_sources()
    if only:
        S = {k: S[k] for k in only}
    jobs_c = [(n, s, kh, mn) for n, s in S.items() for kh in KH for mn in MEMBERS]
    if which == "extra":   # beyond the requested grid: Na-side terms, independent constants (Q from MD; K_Na 0.82 /M SDS)
        jobs_c = [(n, s, kh, mn, t) for n, s in S.items() if n != "none" for kh in KH for mn in MEMBERS for t in ("Q", "KNa")]
        which = "cohonly"
    jobs_b = [(n, s, on) for n, s in S.items() for on in (False, True)]
    old = json.load(open(OUTJ)) if os.path.exists(OUTJ) else []
    with Pool(6) as pool:
        res = []
        if which in ("all", "bonly"):
            res += pool.map(job_b, jobs_b)
            print(f"B jobs done: {len(jobs_b)}", flush=True)
        if which in ("all", "cohonly"):
            res += pool.map(job_coh, jobs_c)
            print(f"C-OH jobs done: {len(jobs_c)}", flush=True)
    key = lambda d: (d["picture"], d["attraction"], str(d["Kh"]), d["member"])
    merged = {key(d): d for d in old}
    merged.update({key(d): d for d in res})
    json.dump(list(merged.values()), open(OUTJ, "w"), indent=1, default=float)
    print(f"wrote {OUTJ}: {len(merged)} rows")
