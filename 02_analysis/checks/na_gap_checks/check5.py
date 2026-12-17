"""Check 5 (data side) and the concentration/pH part of check 2, point by point.
For every measured point with Pi_meas > 5 mN/m (Pi = own gamma0 - gamma): fold error = C_model(Pi_meas) / C_meas,
with the range from Pi_meas +- 0.3 mN/m.  gamma0: Le = mean of the curve's own points <= 1 uM; Alraigi = their own
lowest-concentration point (72.8); Zhou: 72.0 (no own value in Table 2; +-1 mN/m shown separately).
Variants: base and the closures, read K0 from checks_results.json.  -> check5_points.csv, check5_summary.txt"""
import os, sys, json, csv
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(os.path.dirname(HERE), "fix_combinations")
sys.path.insert(0, HERE); sys.path.insert(0, FIX)
from run_checks import BASES, VARIANTS
RES = json.load(open(os.path.join(HERE, "checks_results.json")))
SHOW = ["base", "4 Na Stern 0.82/M", "4 Na MD contact (Q)", "3+4 KNa +2 pKa 3.8", "3+4 Q +2 pKa 3.8"]
META = {"Le2022": dict(lab="Le (Adelaide)", method="pendant drop", T=20, purity=96, form_na="PFOA acid + NaOH",
                       pH="5-7 measured, unbuffered"),
        "Alraigi2026": dict(lab="Alraigi (Kansas)", method="Kibron probe, 60 min", T=21, purity=95, form_na="free acid",
                            pH="not stated; bulk -log C"),
        "Zhou2026": dict(lab="Zhou", method="Wilhelmy plate, 1 h", T=25, purity=95, form_na="free acid",
                         pH="not stated; bulk -log C")}


def job(args):
    base, vname, mn = args
    os.chdir(FIX)
    from nagap_lib import M
    import combos as CB
    opt, natag = VARIANTS[vname]
    M["OPT"].clear(); M["OPT"].update(opt)
    src, s, kh = BASES[base]
    K0 = next(d["K0_cm"] for d in RES if d["base"] == base and d["variant"] == vname and d["member"] == mn)
    v = (*CB.MEMBERS[mn][:4], K0)
    kw = dict(Gm=s["Gm"], a_na=s["a"], a_ca=None, Kh=kh, prot="intrinsic",
              Qc=11.0 if natag == "Q" else 0.0, KNa=0.82 if natag == "KNa" else 0.0)
    rows = []
    for c in CB.COND:
        ds, lab, na, ca, counter, pH, Cm, gam, g0, kind = c
        g0 = CB.g0_of(c); pH = pH or 6.0
        Cf = np.logspace(-8, np.log10(Cm.max()) + 1.0, 140)
        Pf = M["curve"](v, na, ca, counter, pH, Cf, kw)
        Pf = np.maximum.accumulate(Pf)          # first crossing (condensation kinks)
        for Ci, gi in zip(Cm, gam):
            P = g0 - gi
            if P <= 5:
                continue
            def cm(p):
                return 10 ** np.interp(p, Pf, np.log10(Cf), right=np.nan)
            f, lo, hi = cm(P) / Ci, cm(P - 0.3) / Ci, cm(P + 0.3) / Ci
            pHb = -np.log10(Ci) if counter == "H" else pH
            rows.append(dict(base=base, variant=vname, member=mn, ds=ds, set=lab, na=na, ca=ca, C=Ci, Pi=P, fold=f,
                             fold_lo=lo, fold_hi=hi, pH_bulk=pHb))
    return rows


if __name__ == "__main__":
    jobs = [(b, v, mn) for b in BASES for v in SHOW for mn in ("E1 Creux", "E2 Yang", "E3 Takahashi+Najafi", "E4 all labs")]
    with Pool(6) as p:
        rows = [r for rr in p.imap_unordered(job, jobs) for r in rr]
    with open(os.path.join(HERE, "check5_points.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("points", len(rows))
