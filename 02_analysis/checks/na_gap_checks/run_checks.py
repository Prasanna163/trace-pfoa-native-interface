"""Run the sodium-gap checks through the grid's own job (combos.job_coh: K0 refit on Lyu, every trace test, every
tension set), with the patched calculator nagap_lib.  Nothing fitted to tension.  -> checks_results.json"""
import os, sys, json
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(os.path.dirname(HERE), "fix_combinations")
sys.path.insert(0, HERE); sys.path.insert(0, FIX)

BASES = {"registered": ("none", dict(Gm=4e-6, a=0.0), 0.0), "minimal": ("v06", dict(Gm=2.47e-6, a=1.9), 15.0)}
# name: (OPT, natag)   natag 'KNa' = Stern Na binding 0.82 /M (Kralchevsky 1999 SDS); 'Q' = MD Na contact fractions
VARIANTS = {"base": ({}, ""),
            "1 +Pi_d again (double count)": ({"pid": 1}, ""),
            "2 pKa 0.5": ({"pKs": 0.5}, ""), "2 pKa 1.0": ({"pKs": 1.0}, ""), "2 pKa 3.0": ({"pKs": 3.0}, ""),
            "2 pKa 3.8": ({"pKs": 3.8}, ""),
            "3 displacement": ({"disp": 1}, ""),
            "4 Na Stern 0.82/M": ({}, "KNa"), "4 Na MD contact (Q)": ({}, "Q"),
            "3+4 KNa": ({"disp": 1}, "KNa"), "3+4 Q": ({"disp": 1}, "Q"),
            "3+4 KNa +2 pKa 3.8": ({"disp": 1, "pKs": 3.8}, "KNa"), "3+4 Q +2 pKa 3.8": ({"disp": 1, "pKs": 3.8}, "Q"),
            "3+4 KNa +2 pKa 0.5": ({"disp": 1, "pKs": 0.5}, "KNa"), "3+4 Q +2 pKa 0.5": ({"disp": 1, "pKs": 0.5}, "Q")}


def job(args):
    base, vname = args
    os.chdir(FIX)
    from nagap_lib import M
    import combos as CB
    CB.state, CB.curve = M["state"], M["curve"]
    opt, natag = VARIANTS[vname]
    M["OPT"].clear(); M["OPT"].update(opt)
    src, s, kh = BASES[base]
    outs = [CB.job_coh((src, s, kh, mn, natag) if natag else (src, s, kh, mn)) for mn in CB.MEMBERS]
    for o in outs:
        o.update(base=base, variant=vname)
    return outs


if __name__ == "__main__":
    only = sys.argv[1:] or None
    jobs = [(b, v) for b in BASES for v in VARIANTS if not only or v in only]
    with Pool(6) as p:
        res = [o for outs in p.imap_unordered(job, jobs) for o in outs]
    fn = os.path.join(HERE, "checks_results.json")
    old = json.load(open(fn)) if os.path.exists(fn) and only else []
    key = lambda d: (d["base"], d["variant"], d["member"])
    m = {key(d): d for d in old}; m.update({key(d): d for d in res})
    json.dump(list(m.values()), open(fn, "w"), indent=1, default=float)
    print("wrote", len(m))
