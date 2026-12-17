"""
Test v0.9 picture C-OH against every calcium surface-tension set we could get numbers for, like with like:
the model's own tension curve gamma(C) (Gibbs integration of the model isotherm, including the counter-ion term,
so that a salt-free curve gets its factor ~2) compared with the measured tension points.  Nothing is fitted.

Data (05_findings/calcium_datasets):
  le2022_fig1_ACE.csv        Le et al. 2022 STOTEN 819 151987, Na-PFOA in NaCl (A), Ca-PFOA in CaCl2 (C), Na-PFOA in NaCl+CaCl2 (E)
  alraigi2026_fig5c_pfoa.csv Alraigi et al. 2026 Colloids Surf A 732 139214, PFOA acid in DI, 0.06 M NaCl, 0.06 M CaCl2
  zhou2026_table2_pfoa.csv   Zhou et al. 2026 Langmuir 42 6623, gamma at 0.4 mM PFOA acid in none / 0.1 M NaCl / 10, 100 mM CaCl2

Model: members E1-E4 (native sites, K0) exactly as model_calculator.py; terms fixed in advance:
  V1 registered: Langmuir cap Gamma_m 4 umol/m2
  V2 F-free Frumkin (v0.9 SI S10/S13): Gamma_m 2.63, a -0.65 (Na), Ca-specific a +2.12 when Ca2+ is present
  V3 F-tot Frumkin: Gamma_m 4, a -2.80 (Na), Ca-specific a +1.36
  +Kh15: Ca head binding y = K_h a_Ca e^{2 phi0}, K_h = 15 /M (Ca-acetate log K1 1.18, I = 0); paired head carries +1
  Protonation (v0.9 SI 'Protonation at the interface'): factor 1 + 10^(pKa_s - pH), pKa_s = 2.2 (Musegades 2024);
  'apparent' form (bulk pH, as written in the SI) by default, 'intrinsic' (local pH, x e^{phi0}) as a sensitivity.
  PFOA counter-ion follows each paper: Na (Le A, E), Ca (Le C), H+ (free acid: Alraigi, Zhou; pH = -log10 C).
  Le pH not fixed by the paper (5-7): 6 used; 5 and 7 as a check.  Concentrations, not activities (as registered).
Outputs: results_calcium_datasets.txt, curves_calcium_datasets.csv
"""
import os
import sys
import csv
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
AN = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.abspath(os.path.join(AN, "..", "05_findings", "calcium_datasets"))
g = {"__file__": os.path.join(AN, "model_calculator.py"), "__name__": "mc"}
exec(open(g["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], g)
MEMBERS, pmem = g["MEMBERS"], g["pmem"]
F, R, T, EPS = g["F"], g["R"], g["T"], g["EPS"]
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


def theta_of(X, a):
    """lowest root of ln(th/(1-th)) - 2 a th = ln X (adsorption branch)"""
    if X <= 0:
        return 0.0
    if a == 0.0:
        return X / (1 + X)
    h = lambda th: np.log(th / (1 - th)) - 2 * a * th - np.log(X)
    grid = np.concatenate((np.logspace(-14, -1, 60), np.linspace(0.1, 1 - 1e-9, 200)))
    v = h(grid)
    i = np.argmax(v > 0)
    return brentq(h, grid[i - 1], grid[i], xtol=1e-16) if i > 0 else grid[i]


BG = 2.5e-6     # M background 1:1 salt, as in every registered prediction


def bulk(na, ca, C, counter, pH):
    """species (name, z, c mol/m3); C in mol/m3"""
    if counter == "H":
        cH = C + 1e-4 + 1e-12          # free acid fully dissociated (pKa_b <= 1.4) + water
        pH = -np.log10(cH / 1000)
        cOH = 1e-14 / (cH / 1000) * 1000
    else:
        cH = cOH = 1000 * (10 ** -pH + 10 ** -(14 - pH))     # as in regulated_interface.solve (added to both sides)
    sp = [("Na", 1, 1000 * (na + BG) + (C if counter == "Na" else 0.0)), ("H", 1, cH),
          ("Cl", -1, 1000 * (na + 2 * ca + BG)), ("OH", -1, cOH), ("A", -1, C),
          ("Ca", 2, 1000 * ca + (C / 2 if counter == "Ca" else 0.0))]
    return [s for s in sp if s[2] > 0], pH


def state(v, na, ca, C, counter, pH, Gm, a_na, a_ca, Kh, KNa=0.0, prot="apparent", pKs=2.2):
    p = pmem(v); K0 = v[4] / 100
    sp, pH = bulk(na, ca, C, counter, pH)
    cCa = sum(c for n, z, c in sp if n == "Ca") / 1000
    I = 0.5 * sum(z * z * c for n, z, c in sp) / 1000
    sI = np.sqrt(I); f2 = 10 ** (-0.5 * 4 * (sI / (1 + sI) - 0.2 * I))
    aCa = cCa * f2
    aH = 10 ** -pH
    f1 = 10 ** (-0.5 * (sI / (1 + sI) - 0.2 * I))
    aNa = sum(c for n, z, c in sp if n == "Na") / 1000 * f1
    afr = a_ca if cCa > 0 and a_ca is not None else a_na

    def heads(phi):
        yC = Kh * aCa * np.exp(2 * phi)
        yH = 10 ** pKs * aH * (np.exp(phi) if prot == "intrinsic" else 1.0) if prot else 0.0
        yN = KNa * aNa * np.exp(phi)
        S = 1 + yC + yH + yN
        X = K0 * C * np.exp(-phi) * S / Gm
        th = theta_of(X, afr)
        return th * Gm, yC / S, (yH + yN) / S, yN / S

    def sig2(phi):
        return 2 * EPS * R * T * sum(c * np.expm1(z * phi) for n, z, c in sp)

    def resid(phi):
        sd = np.sqrt(max(sig2(phi), 0)) * np.sign(phi)
        G, fC, fH, fN = heads(phi)
        return sd - (g["native"](phi, pH, p, cCa) + F * G * (1 - 2 * fC - fH))
    phi = brentq(resid, -20, 30, xtol=1e-12)
    G, fC, fH, fN = heads(phi)
    fH = fH - fN

    # diffuse-layer excess of each species, Gamma_i = int c_i (e^{z phi} - 1) / |phi'| dphi between 0 and phi0
    k2 = 2 * F ** 2 / (EPS * R * T)
    def dex(z, c):
        if abs(phi) < 1e-10:
            return 0.0
        f = lambda x: c * np.expm1(z * x) / np.sqrt(max(k2 * sum(cc * np.expm1(zz * x) for n, zz, cc in sp), 1e-300))
        lo, hi = (0.0, phi) if phi > 0 else (phi, 0.0)
        return quad(f, lo, hi, limit=200)[0]
    D = {n: dex(z, c) for n, z, c in sp}
    # native-site bound species (mol/m2)
    xoh = p["Koh"] * 10 ** -(14 - pH) * np.exp(-phi); xh = p["Kh"] * aH * np.exp(phi)
    xca = p["Kca"] * cCa * np.exp(2 * phi) if cCa > 0 else 0.0
    den = 1 + xoh * (1 + xca) + xh
    nOH, nH, nCa = p["Ns"] * xoh * (1 + xca) / den, p["Ns"] * xh / den, p["Ns"] * xoh * xca / den
    return dict(phi=phi, G=G, fC=fC, fH=fH, fN=fN, D=D, nOH=nOH, nH=nH, nCa=nCa, sp=sp, pH=pH)


def gibbs_integrand(st, C, counter):
    """d(Pi/RT)/dlnC = Gamma_A,tot + Gamma_counter,tot * dln c_counter/dlnC"""
    GA = st["G"] + st["D"].get("A", 0.0)
    cmap = {n: c for n, z, c in st["sp"]}
    if counter == "Na":
        Gc, nu, cc = st["D"].get("Na", 0.0) + st["G"] * st["fN"], 1.0, cmap["Na"]
    elif counter == "Ca":
        Gc, nu, cc = st["D"].get("Ca", 0.0) + st["nCa"] + st["G"] * st["fC"], 0.5, cmap["Ca"]
    else:   # H+: dln a_OH = -dln a_H
        Gc = st["D"].get("H", 0.0) - st["D"].get("OH", 0.0) + st["nH"] - st["nOH"] + st["G"] * st["fH"]
        nu, cc = 1.0, cmap["H"]
    return GA + Gc * nu * C / cc


def curve(v, na, ca, counter, pH, Cmol, kw):
    """Pi (mN/m) at the concentrations Cmol (mol/L), integrated from 1e-10 M"""
    lgrid = np.linspace(-10, np.log10(max(Cmol)) + 0.01, 90)
    lgrid = np.unique(np.concatenate((lgrid, np.log10(Cmol))))
    vals = []
    for lc in lgrid:
        C = 10 ** lc * 1000
        st = state(v, na, ca, C, counter, pH, **kw)
        vals.append(gibbs_integrand(st, C, counter))
    vals = np.array(vals)
    ln = lgrid * np.log(10)
    Pi = R * T * (vals[0] + np.concatenate(([0.0], np.cumsum(0.5 * (vals[1:] + vals[:-1]) * np.diff(ln))))) * 1e3
    return np.interp(np.log10(Cmol), lgrid, Pi)


VAR = {"V1 registered (Langmuir, Gm 4)": dict(Gm=4e-6, a_na=0.0, a_ca=None, Kh=0.0),
       "V1 + Kh15": dict(Gm=4e-6, a_na=0.0, a_ca=None, Kh=15.0),
       "V2 F-free + Ca a": dict(Gm=2.63e-6, a_na=-0.65, a_ca=2.12, Kh=0.0),
       "V2 + Kh15": dict(Gm=2.63e-6, a_na=-0.65, a_ca=2.12, Kh=15.0),
       "V3 F-tot + Ca a": dict(Gm=4e-6, a_na=-2.80, a_ca=1.36, Kh=0.0),
       "V3 + Kh15": dict(Gm=4e-6, a_na=-2.80, a_ca=1.36, Kh=15.0)}


def load(fn):
    return list(csv.DictReader(open(os.path.join(DATA, fn), encoding="utf-8")))


# ------------------------------------------------------------------ conditions
COND = []   # (dataset, label, na, ca, counter, pH, C array M, gamma array, gamma0_lab, kind)
le = load("le2022_fig1_ACE.csv")
for key in sorted({(r["panel"], float(r["nacl_M"]), float(r["cacl2_M"])) for r in le}):
    pts = sorted((float(r["pfoa_M"]), float(r["gamma_mN_m"])) for r in le if (r["panel"], float(r["nacl_M"]), float(r["cacl2_M"])) == key)
    if key[0] == "E" and key[1] == 0.0:
        continue     # identical to panel A, no salt
    counter = "Ca" if key[0] == "C" else "Na"
    lab = f"Le {key[0]}: {counter}-PFOA, NaCl {key[1]*1000:g} mM, CaCl2 {key[2]*1000:g} mM"
    COND.append(("Le2022", lab, key[1], key[2], counter, 6.0, np.array([q[0] for q in pts]), np.array([q[1] for q in pts]), None, "curve"))
al = load("alraigi2026_fig5c_pfoa.csv")
for w in ("DI", "0.06 M NaCl", "0.06 M CaCl2"):
    pts = sorted((float(r["pfoa_M"]), float(r["gamma_mN_m"])) for r in al if r["water"] == w and float(r["pfoa_ppm"]) > 0.5)
    na, ca = (0.06, 0.0) if "NaCl" in w else ((0.0, 0.06) if "CaCl2" in w else (0.0, 0.0))
    COND.append(("Alraigi2026", f"Alraigi: PFOA acid, {w}", na, ca, "H", None, np.array([q[0] for q in pts]), np.array([q[1] for q in pts]), 72.8, "curve"))
zh = load("zhou2026_table2_pfoa.csv")
for r in zh:
    COND.append(("Zhou2026", f"Zhou: PFOA acid 0.4 mM, {r['water']}", float(r["nacl_M"]), float(r["cacl2_M"]), "H", None,
                 np.array([0.0004]), np.array([float(r["gamma_mN_m"])]), 72.0, "point"))


def c_at_pi(C, Pi, target):
    """log10 C where Pi first reaches target (interpolated in log C); nan if never"""
    lc = np.log10(C)
    for i in range(1, len(Pi)):
        if Pi[i - 1] < target <= Pi[i]:
            return lc[i - 1] + (target - Pi[i - 1]) * (lc[i] - lc[i - 1]) / (Pi[i] - Pi[i - 1])
    return np.nan


def run(prot="apparent", pH_le=6.0, variants=VAR, store=None):
    res = {}
    for ds, lab, na, ca, counter, pH, Cm, gam, g0, kind in COND:
        if ds == "Le2022":
            pH = pH_le
            g0 = float(np.mean(gam[Cm <= 1.01e-6]))          # lab's own zero-PFOA level (points at <= 1 uM)
        Pi_d = g0 - gam
        Cf = np.logspace(-8, np.log10(max(Cm)) + 0.3, 70)
        for vn, kw in variants.items():
            rows = []
            for mn, v in MEMBERS.items():
                kk = dict(kw, prot=prot)
                Pm = curve(v, na, ca, counter, pH, Cm, kk)
                Pf = curve(v, na, ca, counter, pH, Cf, kk)
                rows.append(dict(member=mn, Pi_model=Pm, Pi_fine=Pf))
                if store is not None:
                    for c_, p_ in zip(Cf, Pf):
                        store.append(dict(dataset=ds, condition=lab, variant=vn, member=mn, pfoa_M=f"{c_:.4g}", gamma_model=round(g0 - p_, 3)))
            res[(lab, vn)] = dict(ds=ds, kind=kind, Cm=Cm, Pi_d=Pi_d, g0=g0, rows=rows, Cf=Cf)
    return res


def summarize(res, title):
    say("=" * 140)
    say(title)
    say("=" * 140)
    say("Pi = gamma0(lab) - gamma.  'lgC10': log10 of the PFOA concentration (M) where Pi reaches 10 mN/m (measured vs model, member range);")
    say("'shift' = model lgC10 - measured lgC10 (negative = model adsorbs too strongly; positive = too weakly).  RMSE over the measured points.")
    labs = list(dict.fromkeys(k[0] for k in res))
    vns = list(dict.fromkeys(k[1] for k in res))
    for vn in vns:
        say(f"\n--- {vn}")
        say(f"{'condition':52s}{'meas lgC10':>11s}{'model lgC10':>16s}{'shift':>16s}{'RMSE mN/m':>14s}   Pi at top C: meas / model")
        for lab in labs:
            r = res[(lab, vn)]
            if r["kind"] == "point":
                pm = [x["Pi_model"][0] for x in r["rows"]]
                say(f"{lab:52s}{'':>11s}{'':>16s}{'':>16s}{'':>14s}   Pi(0.4 mM) {r['Pi_d'][0]:.1f} / {min(pm):.1f}-{max(pm):.1f}")
                continue
            md = c_at_pi(r["Cm"], r["Pi_d"], 10.0)
            mm = [c_at_pi(r["Cf"], x["Pi_fine"], 10.0) for x in r["rows"]]
            rm = [np.sqrt(np.mean((x["Pi_model"] - r["Pi_d"]) ** 2)) for x in r["rows"]]
            pt = [x["Pi_model"][-1] for x in r["rows"]]
            sh = [m - md for m in mm]
            say(f"{lab:52s}{md:11.2f}{(f'{np.nanmin(mm):.2f} to {np.nanmax(mm):.2f}'):>16s}{(f'{np.nanmin(sh):+.2f} to {np.nanmax(sh):+.2f}'):>16s}"
                f"{(f'{min(rm):.1f}-{max(rm):.1f}'):>14s}   {r['Pi_d'][-1]:.1f} / {min(pt):.1f}-{max(pt):.1f}")


def ca_gain(res, title):
    """the calcium-specific test: how much further the Ca curve sits left of its Na partner, measured vs model"""
    PAIRS = [("Le C: Ca-PFOA, NaCl 0 mM, CaCl2 0 mM", "Le A: Na-PFOA, NaCl 0 mM, CaCl2 0 mM", "Ca vs Na counter-ion, no salt"),
             ("Le C: Ca-PFOA, NaCl 0 mM, CaCl2 10 mM", "Le A: Na-PFOA, NaCl 50 mM, CaCl2 0 mM", "10 mM CaCl2 vs 50 mM NaCl (I 30 vs 50 mM)"),
             ("Le C: Ca-PFOA, NaCl 0 mM, CaCl2 150 mM", "Le A: Na-PFOA, NaCl 500 mM, CaCl2 0 mM", "150 mM CaCl2 vs 500 mM NaCl (I 450 vs 500 mM)"),
             ("Le E: Na-PFOA, NaCl 10 mM, CaCl2 5 mM", "Le A: Na-PFOA, NaCl 50 mM, CaCl2 0 mM", "10 NaCl + 5 CaCl2 vs 50 mM NaCl (I 25 vs 50)"),
             ("Le E: Na-PFOA, NaCl 100 mM, CaCl2 50 mM", "Le A: Na-PFOA, NaCl 200 mM, CaCl2 0 mM", "100 NaCl + 50 CaCl2 vs 200 mM NaCl (I 250 vs 200)"),
             ("Alraigi: PFOA acid, 0.06 M CaCl2", "Alraigi: PFOA acid, 0.06 M NaCl", "0.06 M CaCl2 vs 0.06 M NaCl"),
             ("Alraigi: PFOA acid, 0.06 M NaCl", "Alraigi: PFOA acid, DI", "0.06 M NaCl vs DI (Na control)")]
    say("\n" + "=" * 140)
    say(title)
    say("=" * 140)
    say("gain = 10^(lgC10[partner] - lgC10[Ca water]): how many times less PFOA the Ca water needs to reach Pi = 10 mN/m.")
    say("Zhou (single point): ratio of Pi at 0.4 mM.")
    vns = list(dict.fromkeys(k[1] for k in res))
    say(f"{'pair':52s}{'measured':>10s}" + "".join(f"{v[:20]:>22s}" for v in vns))
    for a, b, nm in PAIRS:
        if (a, vns[0]) not in res:
            continue
        ra, rb = res[(a, vns[0])], res[(b, vns[0])]
        meas = 10 ** (c_at_pi(rb["Cm"], rb["Pi_d"], 10) - c_at_pi(ra["Cm"], ra["Pi_d"], 10))
        line = f"{nm:52s}{meas:10.2f}"
        for vn in vns:
            ra, rb = res[(a, vn)], res[(b, vn)]
            gg = [10 ** (c_at_pi(rb["Cf"], y["Pi_fine"], 10) - c_at_pi(ra["Cf"], x["Pi_fine"], 10)) for x, y in zip(ra["rows"], rb["rows"])]
            line += f"{(f'{np.nanmin(gg):.2f}-{np.nanmax(gg):.2f}'):>22s}"
        say(line)
    zp = [("Zhou: PFOA acid 0.4 mM, 10 mM CaCl2", "Zhou: PFOA acid 0.4 mM, 100 mM NaCl", "Zhou Pi ratio 10 mM CaCl2 / 100 mM NaCl"),
          ("Zhou: PFOA acid 0.4 mM, 100 mM CaCl2", "Zhou: PFOA acid 0.4 mM, 100 mM NaCl", "Zhou Pi ratio 100 mM CaCl2 / 100 mM NaCl"),
          ("Zhou: PFOA acid 0.4 mM, 100 mM NaCl", "Zhou: PFOA acid 0.4 mM, none", "Zhou Pi ratio 100 mM NaCl / none (Na control)")]
    for a, b, nm in zp:
        ra, rb = res[(a, vns[0])], res[(b, vns[0])]
        line = f"{nm:52s}{ra['Pi_d'][0]/rb['Pi_d'][0]:10.2f}"
        for vn in vns:
            ra, rb = res[(a, vn)], res[(b, vn)]
            gg = [x["Pi_model"][0] / y["Pi_model"][0] for x, y in zip(ra["rows"], rb["rows"])]
            line += f"{(f'{min(gg):.2f}-{max(gg):.2f}'):>22s}"
        say(line)


if __name__ == "__main__":
    store = []
    res = run(store=store)
    summarize(res, "MAIN RUN: protonation 'apparent' (pKa_s 2.2 on bulk pH), Le pH 6")
    ca_gain(res, "CALCIUM-SPECIFIC TEST (main run)")
    with open(os.path.join(HERE, "curves_calcium_datasets.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(store[0])); w.writeheader(); w.writerows(store)
    small = {k: VAR[k] for k in ("V1 registered (Langmuir, Gm 4)", "V2 F-free + Ca a", "V2 + Kh15")}
    for prot, pHl, t in (("intrinsic", 6.0, "SENSITIVITY: protonation 'intrinsic' (local pH, x e^phi0)"),
                         ("apparent", 5.0, "SENSITIVITY: Le pH 5"), ("apparent", 7.0, "SENSITIVITY: Le pH 7")):
        r2 = run(prot=prot, pH_le=pHl, variants=small)
        ca_gain(r2, t)
    open(os.path.join(HERE, "results_calcium_datasets.txt"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
