"""Pass/miss tables from combos_results.json -> results_summary.md, pass_table.csv (in 05_findings/fix_combinations).
Criteria (fixed before looking at the table):
  tension curve: |model lgC10 - measured| <= 0.30 (a factor 2 in concentration) for every member; never reaching
                 10 mN/m is a miss
  single point (Zhou): model Pi / measured Pi within 0.80-1.25 for every member
  Na group  = Le A (0-500 mM NaCl, 6 curves), Alraigi 0.06 M NaCl, Zhou 0.1 M NaCl            (8 sets)
  Ca group  = Le C (4 curves), Le E (3 mixed), Alraigi 0.06 M CaCl2, Zhou 10 and 100 mM CaCl2   (10 sets)
  acid (DI) = Alraigi DI, Zhou none   (these are the fit data of the 'lowpH' attraction source)
  Rong same-method Ca/Na (4.94): pass if 3.3-7.4 (within x1.5); Rong columns (~1, 0.7-1.3 read): pass if <= 1.3
  Li 2021 six ratios: chi2 (0.08 log); pass if <= 48 (the registered v0.9 upper value)
  'nine unseen': rms log10 error; pass if <= registered + 0.02
"""
import os, sys, json, csv
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
FIND = os.path.abspath(os.path.join(HERE, "..", "..", "..", "05_findings", "fix_combinations"))
rows = json.load(open(os.path.join(HERE, "combos_results.json")))

NA = ["Le A: Na-PFOA, NaCl 0 mM, CaCl2 0 mM", "Le A: Na-PFOA, NaCl 50 mM, CaCl2 0 mM", "Le A: Na-PFOA, NaCl 100 mM, CaCl2 0 mM",
      "Le A: Na-PFOA, NaCl 200 mM, CaCl2 0 mM", "Le A: Na-PFOA, NaCl 300 mM, CaCl2 0 mM", "Le A: Na-PFOA, NaCl 500 mM, CaCl2 0 mM",
      "Alraigi: PFOA acid, 0.06 M NaCl", "Zhou: PFOA acid 0.4 mM, 100 mM NaCl"]
CA = ["Le C: Ca-PFOA, NaCl 0 mM, CaCl2 0 mM", "Le C: Ca-PFOA, NaCl 0 mM, CaCl2 1 mM", "Le C: Ca-PFOA, NaCl 0 mM, CaCl2 10 mM",
      "Le C: Ca-PFOA, NaCl 0 mM, CaCl2 150 mM", "Le E: Na-PFOA, NaCl 1 mM, CaCl2 0.5 mM", "Le E: Na-PFOA, NaCl 10 mM, CaCl2 5 mM",
      "Le E: Na-PFOA, NaCl 100 mM, CaCl2 50 mM", "Alraigi: PFOA acid, 0.06 M CaCl2", "Zhou: PFOA acid 0.4 mM, 10 mM CaCl2",
      "Zhou: PFOA acid 0.4 mM, 100 mM CaCl2"]
ACID = ["Alraigi: PFOA acid, DI", "Zhou: PFOA acid 0.4 mM, none"]
PAIRS = [("Le C: Ca-PFOA, NaCl 0 mM, CaCl2 10 mM", "Le A: Na-PFOA, NaCl 50 mM, CaCl2 0 mM", "10 mM CaCl2 vs 50 mM NaCl"),
         ("Le C: Ca-PFOA, NaCl 0 mM, CaCl2 150 mM", "Le A: Na-PFOA, NaCl 500 mM, CaCl2 0 mM", "150 mM CaCl2 vs 500 mM NaCl"),
         ("Le E: Na-PFOA, NaCl 10 mM, CaCl2 5 mM", "Le A: Na-PFOA, NaCl 50 mM, CaCl2 0 mM", "10 NaCl+5 CaCl2 vs 50 NaCl"),
         ("Alraigi: PFOA acid, 0.06 M CaCl2", "Alraigi: PFOA acid, 0.06 M NaCl", "Alraigi CaCl2 vs NaCl")]
ATT_ORDER = ["none", "v06", "md_eos", "lowpH", "v06+Q", "lowpH+Q", "md_eos+Q", "v06+KNa", "lowpH+KNa", "md_eos+KNa"]
ATT_NAME = {"none": "none (registered)", "v06": "v0.6 MD F-att (a +1.9)", "md_eos": "neutral MD EOS", "lowpH": "low-pH tension fit",
            "v06+Q": "v0.6 F-att + MD Na charge corr. Q (extra)", "lowpH+Q": "low-pH fit + MD Q (extra)", "md_eos+Q": "MD EOS + MD Q (extra)",
            "v06+KNa": "v0.6 F-att + Na head binding 0.82 /M (extra)", "lowpH+KNa": "low-pH fit + K_Na 0.82 (extra)", "md_eos+KNa": "MD EOS + K_Na 0.82 (extra)"}

groups = {}
for r in rows:
    groups.setdefault((r["picture"], r["attraction"], str(r["Kh"])), []).append(r)


def setval(rs, lab):
    """(pass, text) for one dataset over the members"""
    t = [r["tension"][lab] for r in rs]
    if t[0]["kind"] == "na_B":
        return None, "n/a"
    if t[0]["kind"] == "point":
        q = [x["model"] / x["meas"] for x in t]
        return all(0.8 <= v <= 1.25 for v in q), f"{min(q):.2f}-{max(q):.2f}x"
    sh = [None if x["model"] is None else x["model"] - x["meas"] for x in t]
    if any(s is None for s in sh):
        return False, "never"
    return all(abs(s) <= 0.30 for s in sh), f"{min(sh):+.2f}..{max(sh):+.2f}"


def rng(v, f="{:.2f}"):
    return f"{f.format(min(v))}-{f.format(max(v))}" if min(v) != max(v) else f.format(v[0])


reg = groups.get(("C-OH", "none", "0.0"))
nine_reg = max(r["nine_rms_log"] for r in reg) if reg else 0.2
summary = []
for key in sorted(groups, key=lambda k: (k[0] != "C-OH", ATT_ORDER.index(k[1]) if k[1] in ATT_ORDER else 9, k[2])):
    rs = groups[key]
    pic, att, kh = key
    na = [setval(rs, l) for l in NA]; ca = [setval(rs, l) for l in CA]; ac = [setval(rs, l) for l in ACID]
    n_na = sum(1 for p, _ in na if p); n_ca = sum(1 for p, _ in ca if p); n_ac = sum(1 for p, _ in ac if p)
    rs_szk = [r["rong_szk"] for r in rs]; rs_col = [r["rong_col"] for r in rs]
    chi = [r["li_chi2"] for r in rs]; nine = [r["nine_rms_log"] for r in rs]
    gains = []
    for a, b, _ in PAIRS:
        ta = [r["tension"][a] for r in rs]; tb = [r["tension"][b] for r in rs]
        g = [10 ** (y["model"] - x["model"]) if (x.get("model") is not None and y.get("model") is not None) else np.nan for x, y in zip(ta, tb)]
        gains.append((10 ** (tb[0]["meas"] - ta[0]["meas"]), g))
    d = dict(picture=pic, attraction=att, Kh=kh, n_na=n_na, n_ca=n_ca, n_acid=n_ac, na=na, ca=ca, acid=ac,
             na_pass=n_na == len(NA), ca_pass=n_ca == len(CA),
             rong_szk=rs_szk, rong_szk_pass=all(3.3 <= x <= 7.4 for x in rs_szk), rong_col=rs_col, rong_col_pass=all(x <= 1.3 for x in rs_col),
             li_chi2=chi, li_pass=max(chi) <= 48.0, nine=nine, nine_pass=max(nine) <= nine_reg + 0.02, gains=gains,
             t2={k: [r["table2"][k] for r in rs] for k in rs[0]["table2"]},
             K0=[r.get("K0_cm", np.nan) for r in rs], lyu=[r.get("lyu_chi2", np.nan) for r in rs], a=[r["a"] for r in rs],
             li=[r["li"] for r in rs])
    summary.append(d)

L = []
L.append("# Pass/miss table, every combination\n")
L.append("Criteria: curve |shift| <= 0.30 log for all four members; Zhou points within 0.80-1.25x; Rong same-method 3.3-7.4; "
         "Rong columns <= 1.3; Li chi2 <= 48; nine-unseen rms <= registered + 0.02. Le rows under B are B's own fit data, not a test.\n")
L.append("| picture | attraction | Ca head binding | Na sets passed | Ca sets passed | acid (DI) | Rong same-method 4.94 | Rong columns ~1 | Li chi2 (6 ratios) | nine unseen rms log | overall |")
L.append("|---|---|---|---|---|---|---|---|---|---|---|")
for d in summary:
    kh = d["Kh"] if d["picture"] == "B" else (f"{float(d['Kh']):g} /M")
    allp = d["na_pass"] and d["ca_pass"] and d["rong_szk_pass"] and d["rong_col_pass"] and d["li_pass"] and d["nine_pass"]
    nn = f"{d['n_acid']}/2" if d["picture"] == "C-OH" else "n/a"
    L.append(f"| {d['picture']} | {ATT_NAME.get(d['attraction'], d['attraction'])} | {kh} | {d['n_na']}/8 {'PASS' if d['na_pass'] else ''} | "
             f"{d['n_ca']}/10 {'PASS' if d['ca_pass'] else ''} | {nn} | {rng(d['rong_szk'])} {'pass' if d['rong_szk_pass'] else 'miss'} | "
             f"{rng(d['rong_col'])} {'pass' if d['rong_col_pass'] else 'miss'} | {rng(d['li_chi2'], '{:.0f}')} {'pass' if d['li_pass'] else 'miss'} | "
             f"{rng(d['nine'], '{:.3f}')} {'pass' if d['nine_pass'] else 'miss'} | {'**ALL PASS**' if allp else ''} |")

L.append("\n## Per-dataset shifts (model lgC10 - measured; member range) or Pi ratio for single points\n")
labs = NA + CA + ACID
L.append("| combination | " + " | ".join(l.replace("Na-PFOA, ", "").replace("Ca-PFOA, ", "").replace("PFOA acid", "acid").replace(", CaCl2 0 mM", "") for l in labs) + " |")
L.append("|---|" + "---|" * len(labs))
for d in summary:
    vals = d["na"] + d["ca"] + d["acid"]
    L.append(f"| {d['picture']} / {d['attraction']} / {d['Kh']} | " + " | ".join(("**" + t + "**") if p else t for p, t in vals) + " |")

L.append("\n## Ca/Na gain (how many times less PFOA the Ca water needs for Pi = 10 mN/m)\n")
L.append("| combination | " + " | ".join(f"{n} (meas {gains:.2f})" for (n, gains) in zip([p[2] for p in PAIRS], [g[0] for g in summary[0]['gains']])) + " |")
L.append("|---|" + "---|" * len(PAIRS))
for d in summary:
    L.append(f"| {d['picture']} / {d['attraction']} / {d['Kh']} | " + " | ".join(
        ("never" if np.all(np.isnan(g)) else f"{np.nanmin(g):.1f}-{np.nanmax(g):.1f}") for _, g in d["gains"]) + " |")

L.append("\n## Trace predictions (Table 2 contrasts at 1 ug/L), Lyu calibration and K0\n")
keys = list(summary[0]["t2"])
L.append("| combination | K0 (cm) | Lyu chi2 | " + " | ".join(keys) + " |")
L.append("|---|---|---|" + "---|" * len(keys))
for d in summary:
    L.append(f"| {d['picture']} / {d['attraction']} / {d['Kh']} | {rng(d['K0'], '{:.4f}') if d['picture']=='C-OH' else '-'} | "
             f"{rng(d['lyu'], '{:.1f}') if d['picture']=='C-OH' else '-'} | " + " | ".join((rng(d["t2"][k]) if k in d["t2"] else "-") for k in keys) + " |")

L.append("\n## Li 2021 six ratios (pH 5.6, 6.8 ug/L)\n")
LI_NAMES = ["NaCl 10/1.5", "NaCl 30/1.5", "CaCl2 30/1.5", "Ca/Na 1.5", "Ca/Na 10", "Ca/Na 30"]
_LI = {("NaCl", 1.5): (2.12, 1.03), ("NaCl", 10): (3.66, 1.06), ("NaCl", 30): (4.36, 1.03), ("CaCl2", 1.5): (3.55, 1.08), ("CaCl2", 10): (4.09, 1.12), ("CaCl2", 30): (4.73, 1.14)}
_k = {k: (ru - 1 - (rs - 1) / 0.64) for k, (ru, rs) in _LI.items()}
LI_MEAS = [_k[("NaCl", 10)] / _k[("NaCl", 1.5)], _k[("NaCl", 30)] / _k[("NaCl", 1.5)], _k[("CaCl2", 30)] / _k[("CaCl2", 1.5)],
           _k[("CaCl2", 1.5)] / _k[("NaCl", 1.5)], _k[("CaCl2", 10)] / _k[("NaCl", 10)], _k[("CaCl2", 30)] / _k[("NaCl", 30)]]
L.append("| combination | " + " | ".join(f"{n} (meas {m:.2f})" for n, m in zip(LI_NAMES, LI_MEAS)) + " |")
L.append("|---|" + "---|" * 6)
for d in summary:
    li = np.array(d["li"])
    L.append(f"| {d['picture']} / {d['attraction']} / {d['Kh']} | " + " | ".join(rng(list(li[:, j])) for j in range(6)) + " |")

open(os.path.join(FIND, "results_summary.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1, default=lambda o: None if (isinstance(o, float) and np.isnan(o)) else str(o))
with open(os.path.join(FIND, "pass_table.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["picture", "attraction", "Ca_binding", "Na_sets_passed_of_8", "Ca_sets_passed_of_10", "acid_DI_passed_of_2",
                "rong_same_method_min", "rong_same_method_max", "rong_columns_min", "rong_columns_max", "li_chi2_min", "li_chi2_max",
                "nine_unseen_rms_max", "all_pass"])
    for d in summary:
        allp = d["na_pass"] and d["ca_pass"] and d["rong_szk_pass"] and d["rong_col_pass"] and d["li_pass"] and d["nine_pass"]
        w.writerow([d["picture"], d["attraction"], d["Kh"], d["n_na"], d["n_ca"], d["n_acid"], f"{min(d['rong_szk']):.2f}", f"{max(d['rong_szk']):.2f}",
                    f"{min(d['rong_col']):.2f}", f"{max(d['rong_col']):.2f}", f"{min(d['li_chi2']):.1f}", f"{max(d['li_chi2']):.1f}",
                    f"{max(d['nine']):.3f}", allp])
print("\n".join(L[:30]))
