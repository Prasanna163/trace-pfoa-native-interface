"""Pass/miss summary for hybrid_results.json, same criteria as fix_combinations (curve |shift| <= 0.30 for all members;
Zhou points 0.80-1.25x)."""
import json, os, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "hybrid_results.json")))
labs = list(R[0]["tension"].keys())
def is_ca(lab): return "Ca-PFOA" in lab or ("CaCl2" in lab and "CaCl2 0 mM" not in lab)
def is_acid_di(lab): return ("DI" in lab or "none" in lab)
out = []
def group(lab):
    if is_acid_di(lab): return "acid"
    return "Ca" if is_ca(lab) else "Na"
for base in ("registered", "minimal"):
    rows = [r for r in R if r["base"] == base]
    for model in ("C", "B", "C+B", "C|B", "BRU", "C+BRU", "C|BRU"):
        if base == "minimal" and model in ("B", "BRU"): continue
        cnt = {"Na": [0, 0], "Ca": [0, 0], "acid": [0, 0]}; det = []
        for lab in labs:
            recs = [r["tension"][lab] for r in rows]
            if model not in recs[0]: det.append(f"{lab}: n/a"); continue
            g = group(lab); kind = recs[0]["kind"]
            if kind == "point":
                rat = [rc[model] / rc["meas"] for rc in recs]
                bad = [x for x in rat if x < 0]   # E4 numerical failure (Pi ~ -1e139), excluded as in fix_combinations
                rat = [x for x in rat if x >= 0]; ok = all(0.80 <= x <= 1.25 for x in rat)
                det.append(f"{lab}: {min(rat):.2f}-{max(rat):.2f}x" + (" (E4 numerical failure excluded)" if bad else ""))
            else:
                sh = [None if rc[model] is None else rc[model] - rc["meas"] for rc in recs]
                ok = all(s is not None and abs(s) <= 0.30 for s in sh)
                det.append(f"{lab}: " + ("never" if any(s is None for s in sh) else f"{min(sh):+.2f}..{max(sh):+.2f}"))
                w = [rc["w_at_pi10"].get(model) for rc in recs if model in rc["w_at_pi10"]]
                if w: det[-1] += f" (theta_X at Pi10 {min(w):.2f}-{max(w):.2f})"
            cnt[g][0] += ok; cnt[g][1] += 1
            if not ok: det[-1] += " MISS"
        out.append((base, model, cnt, det))
lines = []
for base, model, cnt, det in out:
    lines.append(f"\n### {base} base, model {model}: Na {cnt['Na'][0]}/{cnt['Na'][1]}, Ca {cnt['Ca'][0]}/{cnt['Ca'][1]}, acid {cnt['acid'][0]}/{cnt['acid'][1]}")
    lines += ["  " + d for d in det]
cs = [r["tension"][l].get("Cstar_mgL") for r in R for l in labs if r["tension"][l].get("Cstar_mgL")]
lines.append(f"\nPhysical crossover C* (PFAS charge = native charge), all conditions and members: {min(cs):.2f}-{max(cs):.2f} mg/L")
lines.append("\n### Trace: hybrid (C+B) K_i / C-OH K_i, and coverage weights, member range")
for base in ("registered", "minimal"):
    rows = [r for r in R if r["base"] == base]
    for k in rows[0]["trace"]:
        v = [r["trace"][k] for r in rows]
        lines.append(f"  {base:10s} {k:28s} ratio {min(x['hybB_over_C'] for x in v):.4f}-{max(x['hybB_over_C'] for x in v):.4f}  wB {max(x['wB'] for x in v):.1e}  wBRU {max(x['wBRU'] for x in v):.1e}")
    lines.append(f"  {base:10s} Lyu chi2 C-OH {min(r['lyu_chi2']['C'] for r in rows):.1f}-{max(r['lyu_chi2']['C'] for r in rows):.1f}  hybrid C+B {min(r['lyu_chi2']['hybB'] for r in rows):.1f}-{max(r['lyu_chi2']['hybB'] for r in rows):.1f} (K0 not refitted)")
txt = "\n".join(lines); print(txt)
open(os.path.join(HERE, "hybrid_summary.txt"), "w", encoding="utf-8").write(txt)
