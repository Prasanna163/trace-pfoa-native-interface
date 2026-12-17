import os, sys, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv("check5_points.csv")
d["lf"] = np.log10(d.fold)
def grp(s):
    if "DI" in s or "none" in s: return "acid"
    return "Ca" if ("Ca-PFOA" in s or ("CaCl2" in s and "CaCl2 0 mM" not in s)) else "Na"
d["grp"] = d.set.map(grp)
out = []
for (b, v), g in d.groupby(["base", "variant"], sort=False):
    out.append(f"\n### {b} / {v}")
    m = g.groupby(["set", "C", "Pi", "grp", "ds", "pH_bulk"], as_index=False).agg(lf=("lf", "mean"), lo=("fold_lo", "min"), hi=("fold_hi", "max"), n=("lf", "count"))
    for s, gs in m.groupby("set", sort=False):
        ok = gs.lf.notna()
        if ok.sum() >= 3:
            sl = np.polyfit(np.log10(gs.C[ok]), gs.lf[ok], 1)[0]
        else:
            sl = np.nan
        nev = (~ok).sum()
        inside = ((gs.lo <= 1) & (gs.hi >= 1)).sum()
        out.append(f"- [{gs.grp.iloc[0]}] {s}: {len(gs)} pts with Pi>5; fold median {10**gs.lf.median():.2f}x "
                   f"(range {10**gs.lf.min():.2f}-{10**gs.lf.max():.2f}); slope dlog fold/dlog C {sl:+.2f}; "
                   f"within +-0.3 mN/m: {inside}; model never reaches: {nev}")
    na = m[m.grp == "Na"].dropna(subset=["lf"])
    if len(na) > 5:
        X = np.column_stack([np.ones(len(na)), np.log10(na.C), na.pH_bulk, (na.ds == "Le2022").astype(float)])
        coef, *_ = np.linalg.lstsq(X, na.lf, rcond=None)
        out.append(f"  Na points regression: log fold = {coef[0]:+.2f} {coef[1]:+.2f} logC {coef[2]:+.2f} pH {coef[3]:+.2f} [Le lab]  (n {len(na)}; lab, method, purity, T and pH are confounded: 3 labs)")
        for ds, gg in na.groupby("ds"):
            out.append(f"  Na by lab {ds}: median fold {10**gg.lf.median():.2f}x, bulk pH {gg.pH_bulk.min():.1f}-{gg.pH_bulk.max():.1f}")
txt = "\n".join(out); print(txt); open("check5_summary.txt", "w", encoding="utf-8").write(txt)
