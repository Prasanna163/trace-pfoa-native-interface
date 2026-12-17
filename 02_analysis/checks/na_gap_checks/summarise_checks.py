import os, sys, json
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from run_checks import VARIANTS
R = json.load(open(os.path.join(HERE, "checks_results.json")))
def grp(lab):
    if "DI" in lab or "none" in lab: return "acid"
    return "Ca" if ("Ca-PFOA" in lab or ("CaCl2" in lab and "CaCl2 0 mM" not in lab)) else "Na"
out = []
for base in ("registered", "minimal"):
    out.append(f"\n## {base} base\n")
    out.append("| variant | Na pass /8 | Na shift, log (median, range) | Na fold (median) | Ca pass /10 | acid /2 | Lyu chi2 | Li chi2 | nine rms | T2 pH7 100/1 | Rong col |")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for vn in VARIANTS:
        rows = [d for d in R if d["base"] == base and d["variant"] == vn]
        if len(rows) < 4: continue
        labs = rows[0]["tension"].keys(); cnt = {"Na": 0, "Ca": 0, "acid": 0}; nash = []
        for lab in labs:
            recs = [r["tension"][lab] for r in rows]; g = grp(lab)
            if recs[0]["kind"] == "point":
                rat = [rc["model"] / rc["meas"] for rc in recs if rc["model"] >= 0]
                ok = all(0.8 <= x <= 1.25 for x in rat)
                if g == "Na": nash.append(None)
            else:
                sh = [None if rc["model"] is None else rc["model"] - rc["meas"] for rc in recs]
                ok = all(x is not None and abs(x) <= 0.3 for x in sh)
                if g == "Na": nash.append(np.nan if any(x is None for x in sh) else np.mean(sh))
            cnt[g] += ok
        ns = np.array([x for x in nash if x is not None])
        f = lambda k: (min(r[k] for r in rows), max(r[k] for r in rows))
        t2 = (min(r["table2"]["pH7.0 100/1"] for r in rows), max(r["table2"]["pH7.0 100/1"] for r in rows))
        rc = f("rong_col")
        out.append(f"| {vn} | {cnt['Na']} | {np.nanmedian(ns):+.2f} ({np.nanmin(ns):+.2f} to {np.nanmax(ns):+.2f}{', never' if np.isnan(ns).any() else ''}) | {10**np.nanmedian(ns):.1f}x | {cnt['Ca']} | {cnt['acid']} | "
                   f"{f('lyu_chi2')[0]:.1f}-{f('lyu_chi2')[1]:.1f} | {f('li_chi2')[0]:.0f}-{f('li_chi2')[1]:.0f} | {f('nine_rms_log')[0]:.3f}-{f('nine_rms_log')[1]:.3f} | {t2[0]:.2f}-{t2[1]:.2f} | {rc[0]:.2f}-{rc[1]:.2f} |")
    out.append("\nPer Na set, member-mean shift (log) / Zhou ratio:")
    for lab in rows[0]["tension"]:
        if grp(lab) != "Na": continue
        cells = []
        for vn in VARIANTS:
            rr = [d["tension"][lab] for d in R if d["base"] == base and d["variant"] == vn]
            if not rr: continue
            if rr[0]["kind"] == "point": cells.append(f"{np.mean([x['model'] for x in rr])/rr[0]['meas']:.2f}x")
            else: cells.append("never" if any(x["model"] is None for x in rr) else f"{np.mean([x['model']-x['meas'] for x in rr]):+.2f}")
        out.append(f"- {lab}: " + " | ".join(cells))
txt = "\n".join(out); print(txt); open(os.path.join(HERE, "checks_summary.md"), "w", encoding="utf-8").write(txt)
