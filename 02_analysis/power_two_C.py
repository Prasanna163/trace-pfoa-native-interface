"""
Power of the registered design when picture C comes in two versions (2026-11-17).

C-OH  : charge from OH-/H+ sites (registered; members E1-E4 from interface_ensemble.py)
C-imp : charge from ~100 nM surface-active weak-acid impurity (Uematsu, Bonthuis & Netz, Langmuir 2020),
        members E1-E4 refitted to the same bubble data in impurity_charge.py (results_impurity_charge.txt, Sec. 1)
Both families: member x charge scale 0.1-10 (sites for C-OH, impurity concentration for C-imp) + offset, k = 3.

Same design, noise, replicates, simulation count and families A, B as power_pfoa_only.py. Two rules are scored:
  registered : A, B, C-OH only.  B or C must beat A by Delta AIC > 4; |AIC_B - AIC_C| < 2 -> "B~C not separated".
  two-C      : A, B, C-OH, C-imp. Same steps with C = the better C; then C-OH vs C-imp by AIC, |diff| < 2 -> "C, version open".
Also: how far apart the two versions are on the secondary calcium arm (S1), as z = gap / SE of a 5-vs-5 contrast.

Run: python power_two_C.py -> results_power_two_C.txt
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
pw = {"__file__": os.path.join(HERE, "power_pfoa_only.py"), "__name__": "pw"}
exec(open(pw["__file__"], encoding="utf-8").read().split("rng = np.random.default_rng(23)")[0], pw)
im = {"__file__": os.path.join(HERE, "impurity_charge.py"), "__name__": "im"}
exec(open(im["__file__"], encoding="utf-8").read().split('say(f"K_A')[0], im)
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


SALTS, PHS, vec, shapeB = pw["SALTS"], pw["PHS"], pw["vec"], pw["shapeB"]
solve_i = im["solve_i"]
# impurity members, from results_impurity_charge.txt Sec. 1: (c_A nM, pK_a, c_B nM)
IMP = {"E1 Creux": (39, 5.66, 0.5), "E2 Yang": (87, 6.05, 0.2), "E3 Takahashi+Najafi": (67, 6.69, 0.3), "E4 all labs": (48, 6.01, 0.8)}


def qmem(v, scale=1.0):
    return {"cA": scale * v[0] * 1e-6, "pKa": v[1], "cB": scale * v[2] * 1e-6}     # nM -> mol/m3


def phi_i(q, pH, nacl=0.0, cacl2=0.0):
    return solve_i(pH, q, nacl_M=nacl, cacl2_M=cacl2, bg_M=2.5e-6)[0]


def shapeI(v, scale):
    q = qmem(v, scale)
    ref = phi_i(q, 7.0, 1e-3)
    return {pH: np.array([-(phi_i(q, pH, I) - ref) / np.log(10) for I in SALTS]) for pH in PHS}


# self-check against impurity_charge.py (E1 impurity, pH 7: 0.52 / 1.76 / 2.66 vs 1 mM; pH 5.6: 1.61 / 2.17; 5.6/7 1.44)
e1 = shapeI(IMP["E1 Creux"], 1.0)
chk = 10 ** e1[7.0][[0, 2, 3]], 10 ** (e1[5.6][[2, 3]] - e1[5.6][1]), 10 ** e1[5.6][1]
assert np.allclose(chk[0], [0.52, 1.76, 2.66], rtol=0.03) and np.allclose(chk[1], [1.61, 2.17], rtol=0.03) and abs(chk[2] - 1.44) < 0.05, chk

SC = np.logspace(-1, 1, 17)
G_OH = pw["CGRID"]
G_IM = [shapeI(v, s) for v in IMP.values() for s in SC]
BGRID = pw["BGRID"]

TRUTHS = dict(pw["TRUTHS"])
TRUTHS = {("C-OH " + k[2:] if k.startswith("C E") else k): v for k, v in TRUTHS.items()}
for nm, v in IMP.items():
    TRUTHS["C-imp " + nm.split()[0]] = shapeI(v, 1.0)

say("PREDICTIONS OF THE TWO VERSIONS OF C (members, unscaled), K relative to 1 mM NaCl at pH 7")
say(f"{'version':22s}{'pH 7: 0.1/10/100 mM':>24s}{'pH 5.6 (vs pH 7, 1 mM): 0.1/1/10/100':>40s}")
for nm, v in IMP.items():
    for tag, sh in (("C-OH", pw["shapeC"](pw["MEMBERS"][nm], 1.0)), ("C-imp", shapeI(v, 1.0))):
        say(f"{tag + ' ' + nm.split()[0]:22s}{' / '.join(f'{10**sh[7.0][i]:.2f}' for i in (0, 2, 3)):>24s}"
            f"{' / '.join(f'{10**x:.2f}' for x in sh[5.6]):>40s}")

rng = np.random.default_rng(23)
NSIM = 4000
SUMMARY = {}
for phs, nm_d in (((7.0,), "pH 7 only"), ((7.0, 5.6), "pH 7 + pH 5.6")):
    gB = np.array([vec(g, phs) for g in BGRID]); gOH = np.array([vec(g, phs) for g in G_OH]); gIM = np.array([vec(g, phs) for g in G_IM])
    for nrep in (3, 5):
        for s in (0.15, 0.25):
            se = s / np.sqrt(nrep)
            say()
            say(f"DESIGN: NaCl 0.1/1/10/100 mM, {nm_d}, {nrep} replicates, noise {s} log10 ({4*len(phs)*nrep} runs)")
            say(f"   {'truth':26s}{'registered: A / B / C / B~C':>32s}   {'two-C: A / B / C-OH / C-imp / B~C / C open':>46s}")
            for tn, tr in TRUTHS.items():
                Y = vec(tr, phs)[None, :] + rng.normal(0, se, (NSIM, len(phs) * 4))

                def ss(G):
                    Rr = Y[:, None, :] - G[None, :, :]
                    return np.sum((Rr - Rr.mean(2, keepdims=True)) ** 2, 2).min(1)
                aA = np.sum((Y - Y.mean(1, keepdims=True)) ** 2, 1) / se ** 2 + 2
                aB, aOH, aIM = ss(gB) / se ** 2 + 4, ss(gOH) / se ** 2 + 6, ss(gIM) / se ** 2 + 6

                def rule(aC):
                    win = np.minimum(aB, aC) < aA - 4
                    tie = win & (np.abs(aB - aC) < 2)
                    return win, tie, win & ~tie & (aB < aC), win & ~tie & (aC <= aB)
                w, t, b, c = rule(aOH)
                reg = [np.mean(~w), b.mean(), c.mean(), t.mean()]
                aC = np.minimum(aOH, aIM)
                w2, t2, b2, c2 = rule(aC)
                op = c2 & (np.abs(aOH - aIM) < 2)
                two = [np.mean(~w2), b2.mean(), np.mean(c2 & ~op & (aOH < aIM)), np.mean(c2 & ~op & (aIM < aOH)), t2.mean(), op.mean()]
                SUMMARY[(nm_d, nrep, s, tn)] = (reg, two)
                say(f"   {tn:26s}{' / '.join(f'{x:.3f}' for x in reg):>32s}   {' / '.join(f'{x:.3f}' for x in two):>46s}")

say()
say("=" * 110)
say("REGISTERED DESIGN (pH 7 + 5.6, 5 replicates): ranges over the four members of each truth")
say("=" * 110)
for s in (0.15, 0.25):
    say(f"noise {s}:")
    for grp in ("A", "B", "C-OH", "C-imp"):
        keys = [k for k in TRUTHS if k.startswith(grp + " ") or (grp == "A" and k.startswith("A"))]
        keys = [k for k in keys if not (grp == "C-OH" and ("weak" in k or "steep" in k))]
        reg = np.array([SUMMARY[("pH 7 + pH 5.6", 5, s, k)][0] for k in keys]); two = np.array([SUMMARY[("pH 7 + pH 5.6", 5, s, k)][1] for k in keys])
        lab = lambda a: f"{a.min():.2f}-{a.max():.2f}"
        say(f"   truth {grp:6s} registered C {lab(reg[:, 2])}, B {lab(reg[:, 1])}   |   two-C: any C {lab(two[:, 2] + two[:, 3] + two[:, 5])}, "
            f"C-OH {lab(two[:, 2])}, C-imp {lab(two[:, 3])}, version open {lab(two[:, 5])}, B {lab(two[:, 1])}")

say()
say("=" * 110)
say("SECONDARY CALCIUM ARM S1 (CaCl2 vs NaCl at equal ionic strength, pH 7), log10 gap between the versions")
say("=" * 110)
say("C-imp has no Ca-binding term (it cannot fit Yang's Ca shifts, chi2 ~94 on 9 points), so this separates")
say("'Ca binds the charge' from 'Ca only screens', not OH- from impurity as such.")
for I in (1e-3, 1e-2):
    for nm in IMP:
        p = pw["pmem"](pw["MEMBERS"][nm]); q = qmem(IMP[nm])
        oh = np.exp(-(pw["phi0"](p, 7.0, cacl2=I / 3) - pw["phi0"](p, 7.0, I)))
        ip = np.exp(-(phi_i(q, 7.0, cacl2=I / 3) - phi_i(q, 7.0, I)))
        gap = np.log10(oh / ip)
        say(f"   I = {I*1000:4.0f} mM {nm:22s} C-OH {oh:5.2f}  C-imp {ip:5.2f}  gap {gap:5.2f} log10  "
            f"z (5 vs 5 runs) at noise 0.15: {gap/(0.15*np.sqrt(2/5)):5.1f}, at 0.25: {gap/(0.25*np.sqrt(2/5)):5.1f}")

open(os.path.join(HERE, "results_power_two_C.txt"), "w", encoding="utf-8").write("\n".join(OUT))
