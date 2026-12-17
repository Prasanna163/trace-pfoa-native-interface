"""Attraction source 4: one Frumkin constant a from free-acid PFOA tension data, where the head is largely protonated
at the surface (bulk pH 2.2-3.5; interfacial pKa 2.2, Musegades et al. 2024, doi 10.1021/acs.jpcc.3c07235, applied
on the local pH).  This is a FIT, but to data that are not among the targets (no Na or Ca salt, no ratio).
Data: Alraigi 2026 DI curve (vector-read), Zhou 2026 'none' at 0.4 mM (tabulated), Patel 2024 Fig. 2a at zero NaOH
(approximate, read by eye, +-3 mN/m; doi 10.1021/acs.langmuir.3c03398).
Lattice fixed: Gamma_m 2.47 umol/m2 (the v0.6 MD lattice), sensitivity Gamma_m 2.63.  K0 per member as registered.
Output: results_lowpH_fit.txt, lowpH_a.json"""
import os, sys, csv, json, runpy
import numpy as np
from scipy.optimize import minimize_scalar
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
M = runpy.run_path(os.path.join(HERE, "..", "calcium_datasets", "test_calcium_datasets.py"), run_name="lib")
curve, COND, MEMBERS = M["curve"], M["COND"], M["MEMBERS"]
FIND = os.path.abspath(os.path.join(HERE, "..", "..", "..", "05_findings", "fix_combinations"))
OUT = []
def say(s=""):
    print(s, flush=True); OUT.append(s)

C_OF = {c[1]: c for c in COND}
al = C_OF["Alraigi: PFOA acid, DI"]; zh = C_OF["Zhou: PFOA acid 0.4 mM, none"]
pt = list(csv.DictReader(open(os.path.join(FIND, "patel2024_fig2a_freeacid_APPROX.csv"), encoding="utf-8")))
SETS = [("Alraigi DI (Kibron, 21 C)", al[6], 72.8 - al[7], 1.0),
        ("Zhou none (Wilhelmy, 25 C)", zh[6], zh[8] - zh[7], 1.0),
        ("Patel DI (pendant drop, 20 C), approx.", np.array([float(r["pfoa_M"]) for r in pt]), 72.75 - np.array([float(r["gamma_mN_m"]) for r in pt]), 3.0)]


def cost(a, v, Gm, prot, sets=SETS):
    kw = dict(Gm=Gm, a_na=a, a_ca=None, Kh=0.0, prot=prot)
    r = []
    for _, C, Pi, sd in sets:
        r.append(((curve(v, 0.0, 0.0, "H", None, C, kw) - Pi) / sd))
    return float(np.sum(np.concatenate(r) ** 2))


def fit_one(args):
    Gm, prot, mn, loo_on = args
    v = MEMBERS[mn]
    f = minimize_scalar(lambda a: cost(a, v, Gm, prot), bounds=(-3, 1.99), method="bounded", options=dict(xatol=2e-3))
    loo = [minimize_scalar(lambda a: cost(a, v, Gm, prot, [s for s in SETS if s is not ex]), bounds=(-3, 1.99), method="bounded",
                           options=dict(xatol=5e-3)).x for ex in SETS] if loo_on else []
    kw = dict(Gm=Gm, a_na=f.x, a_ca=None, Kh=0.0, prot=prot)
    rm = [float(np.sqrt(np.mean((curve(v, 0, 0, "H", None, C, kw) - Pi) ** 2))) for _, C, Pi, _ in SETS]
    return (Gm, prot, mn), float(f.x), float(f.fun), rm, [float(x) for x in loo]


if __name__ == "__main__":
    from multiprocessing import Pool
    jobs = [(Gm, prot, mn, Gm == 2.47e-6 and prot == "intrinsic") for Gm in (2.47e-6, 2.63e-6) for prot in ("intrinsic", "apparent") for mn in MEMBERS]
    with Pool(6) as pool:
        out = pool.map(fit_one, jobs)
    res = {}
    say("Fits of one Frumkin a to the three free-acid sets (chi2 weights: 1 mN/m for Alraigi and Zhou, 3 mN/m for Patel approx.)")
    say("RMSE columns: Alraigi DI / Zhou none / Patel approx.")
    last = None
    for key, a, c2, rm, loo in out:
        if key[:2] != last:
            say(f"\nGamma_m {key[0]*1e6:.2f}, protonation '{key[1]}' (pKa_s 2.2)"); last = key[:2]
        res[key] = a
        say(f"  {key[2]:22s} a = {a:+.3f}  chi2 {c2:7.1f}  RMSE " + " / ".join(f"{x:.1f}" for x in rm)
            + ("   leave-one-set-out a: " + ", ".join(f"{x:+.2f}" for x in loo) if loo else ""))
    main = [res[(2.47e-6, "intrinsic", m)] for m in MEMBERS]
    say(f"\nMAIN (Gamma_m 2.47, intrinsic): a = {np.mean(main):+.2f} (members {min(main):+.2f} to {max(main):+.2f})")
    json.dump({"Gm": 2.47e-6, "a_by_member": {m: res[(2.47e-6, 'intrinsic', m)] for m in MEMBERS},
               "all": {f"{k[0]*1e6:.2f}|{k[1]}|{k[2]}": v for k, v in res.items()}}, open(os.path.join(HERE, "lowpH_a.json"), "w"), indent=1)
    open(os.path.join(HERE, "results_lowpH_fit.txt"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
