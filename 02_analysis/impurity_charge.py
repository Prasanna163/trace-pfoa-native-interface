"""
Does picture C survive if the bubble charge is trace impurities and not OH-?

Uematsu, Bonthuis & Netz, Langmuir 2020, 36, 3645 (read in full, see 05_findings/beyond_mean_field_checks.md Sec. 9)
replace OH- sites by a surface-active weak acid AH <-> A- + H+ at ~100 nM plus a very weak base B (pK_b 12):
    Gamma_A  = K_A c_A,tot / (1 + 10^(pKa - pH)) e^(-phi)      K_A = z* (e^15.6 - 1), z* = 0.5 nm (dodecyl sulfate)
    Gamma_BH = K_B c_B,tot / (1 + 10^(pH - 14 + pKb)) e^(+phi) K_B = z* (e^14.5 - 1)
    sigma    = F (Gamma_A - Gamma_BH + Gamma_PFAS)  balanced by the Grahame diffuse layer; zeta = psi_0 (their main text).
Same bubble data, same members E1-E4, same blind PFAS tests and decision-rule check as beyond_mean_field.py.
Free per member: c_A, pK_a, c_B (pK_b fixed at 12 as in the paper) = 3, the same count as N_s, K_OH, K_H.
shortcut: adsorbed charge sits on one plane (the paper spreads it over 0.5 nm) and the inorganic ions' own affinities
(|alpha| ~ 1 kT, worth < 10 mV in the paper) are left out; upgrade to their box Poisson-Boltzmann if this model is ever registered.
The impurity model has no calcium binding, so calcium only screens.

Run: python impurity_charge.py -> results_impurity_charge.txt
"""
import os
import sys
import numpy as np
from scipy.optimize import brentq, least_squares, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


NA, ZS, PKB = 6.022e23, 0.5e-9, 12.0
KA, KB = ZS * np.expm1(15.6), ZS * np.expm1(14.5)          # m


def solve_i(pH, q, nacl_M=0.0, cacl2_M=0.0, bg_M=0.0, C=0.0, K0=0.0):
    """returns phi0, Gamma_PFAS, Gamma_A, Gamma_BH (mol/m2); q = {cA, pKa, cB} with concentrations in mol/m3"""
    acid = 10 ** -pH + 10 ** -(14 - pH) + bg_M
    ions = [(+1, 1000 * (nacl_M + acid) + C), (-1, 1000 * (nacl_M + 2 * cacl2_M + acid) + C)]
    if cacl2_M > 0:
        ions.append((+2, 1000 * cacl2_M))
    a = q["cA"] / (1 + 10 ** (q["pKa"] - pH)); b = q["cB"] / (1 + 10 ** (pH - 14 + PKB))

    def state(phi):
        gA, gB, x = KA * a * np.exp(-phi), KB * b * np.exp(phi), K0 * C * np.exp(-phi)
        gam = x / (1 + x / GM)
        return F * (gA - gB + gam), gam, gA, gB

    def sig_d(phi):
        s2 = 2 * EPS * R * T * sum(c * np.expm1(z * phi) for z, c in ions)
        return np.sqrt(max(s2, 0.0)) * np.sign(phi)

    phi = brentq(lambda f: sig_d(f) - state(f)[0], -20, 25, xtol=1e-12, rtol=1e-12)
    return (phi,) + state(phi)[1:]


def parts(zf, sets, bgC):
    """residuals by block for any zeta function zf(pH, nacl_M=, cacl2_M=, bg_M=)"""
    r = {"zeta": [], "ca": [], "iep": []}
    if "creux" in sets:
        for pH, rows in CREUX.items():
            r["zeta"] += [(zf(pH, nacl_M=c, bg_M=bgC) - z) / SD for c, z in rows]
    if "yang" in sets:
        for pH, rows in YANG.items():
            r["zeta"] += [(zf(pH, nacl_M=c) - z) / SD for c, z in rows]
    if "taka" in sets:
        r["zeta"] += [(zf(5.8, nacl_M=c, bg_M=2e-6) - z) / SD for c, z in TAKA]
    if "naj" in sets:
        r["zeta"] += [(zf(pH, nacl_M=1e-2) - z) / SD for pH, z in NAJ]
    for pH, ca, d in YCA:
        r["ca"].append((zf(pH, nacl_M=1e-2, cacl2_M=ca) - zf(pH, nacl_M=1e-2) - d) / SDCA)
    r["iep"].append(zf(2.4, nacl_M=1e-4) / 3.0)
    return {k: np.array(v) for k, v in r.items()}


zcr = lambda p: (lambda pH, **kw: zeta(pH, p, **kw))
zim = lambda q: (lambda pH, **kw: -KT * solve_i(pH, q, **kw)[0])
ALL = ("creux", "yang", "taka", "naj")
MEMBERS = {"E1 Creux": ("creux",), "E2 Yang": ("yang",), "E3 Taka+Najafi": ("taka", "naj"), "E4 all labs": ALL}
FREE = [0, 1, 2, 3, 6]
STARTS = ([-7.4, 8.5, 0.5, 3.3, 1.0, 4.0, -3.6], [-6.5, 7.0, 0.5, 3.3, 1.0, 4.0, -4.5], [-7.8, 10.0, 0.5, 3.3, 1.0, 4.0, -5.0])


def cal_cr(sets):
    """current model, calibrated as registered (zeta + Ca shifts + iep)"""
    best = None
    for x0 in STARTS:
        x0 = np.array(x0)

        def f(xf):
            x = x0.copy(); x[FREE] = xf
            p, bgC = unpack(x)
            return np.concatenate(list(parts(zcr(p), sets, bgC).values()))
        s = least_squares(f, np.clip(x0[FREE], LB[FREE] + 1e-6, UB[FREE] - 1e-6), bounds=(LB[FREE], UB[FREE]))
        if best is None or s.cost < best[1]:
            x = x0.copy(); x[FREE] = s.x
            best = (x, s.cost)
    return unpack(best[0])


def unq(y):
    return {"cA": 10 ** y[0] * 1000, "pKa": y[1], "cB": 10 ** y[2] * 1000}, 10 ** y[3]


def cal_im(sets):
    """impurity model: zeta + iep only (it has no calcium term to fit the Ca shifts with)"""
    best = None
    lo, hi = [-9.5, 3.0, -10.0, -5.7], [-5.0, 9.0, -5.5, -3.5]
    for lcA in (-7.5, -6.5):
        for pKa in (5.0, 7.0):
            for lcB in (-9.0, -7.0):
                def f(y):
                    q, bgC = unq(y)
                    r = parts(zim(q), sets, bgC)
                    return np.concatenate([r["zeta"], r["iep"]])
                s = least_squares(f, [lcA, pKa, lcB, -4.5], bounds=(lo, hi))
                if best is None or s.cost < best[1]:
                    best = (s.x, s.cost)
    return unq(best[0])


def blind(G):
    """G(pH, nacl_M=, cacl2_M=, bg_M=, C=, K0=) -> Gamma_PFAS. K0 refitted on Lyu's six points only."""
    K = lambda cmg, na_mM, K0, pH=7.0, ca_M=0.0: G(pH, nacl_M=na_mM / 1000, cacl2_M=ca_M, bg_M=2.5e-6, C=cmg / MW, K0=K0) / (cmg / MW) * 100
    r = minimize_scalar(lambda lk: sum(((np.log10(K(c, s, 10 ** lk)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA),
                        bounds=(-6, -1), method="bounded")
    K0 = 10 ** r.x
    kp = {pH: K(1.0, 10.0, K0, pH=pH) for pH, *_ in PHT}
    C = 6.8e-3 / MW
    pr = {(salt, I): G(5.6, nacl_M=I / 1000 if salt == "NaCl" else 0.0, cacl2_M=I / 3000 if salt == "CaCl2" else 0.0,
                       bg_M=2.5e-6, C=C, K0=K0) / C * 100 for salt, I in LI}
    rv = [pr[a] / pr[b] for _, a, b in RAT]
    dev = [((np.log10(v) - np.log10(li_k[a] / li_k[b])) / 0.08) ** 2 for v, (_, a, b) in zip(rv, RAT)]
    t = 1e-3
    k7 = {I: K(t, I, K0) for I in (0.1, 1, 10, 100)}; k5 = {I: K(t, I, K0, pH=5.6) for I in (0.1, 1, 10, 100)}
    return dict(K0=K0, aicc=aicc(r.fun, 1), ph=[kp[5] / kp[7], kp[6] / kp[7], kp[8] / kp[7]], rv=rv, c2=sum(dev), c2na=sum(dev[:2]),
                p7=[k7[0.1] / k7[1], k7[10] / k7[1], k7[100] / k7[1]], p5=[k5[10] / k5[1], k5[100] / k5[1]], pH1=k5[1] / k7[1],
                ca=K(t, 0.0, K0, ca_M=1e-3 / 3) / k7[1],
                sh={7.0: np.log10([k7[I] / k7[1] for I in (0.1, 1, 10, 100)]), 5.6: np.log10([k5[I] / k7[1] for I in (0.1, 1, 10, 100)])})


def dgam_i(pH, q, nacl_M=0.0, bg_M=0.0):
    """mN/m: ideal adsorbed layer (-RT Gamma) plus the diffuse layer, as dgamma() in beyond_mean_field.py"""
    phi, _, gA, gB = solve_i(pH, q, nacl_M=nacl_M, bg_M=bg_M)
    c = 1000 * (nacl_M + 10 ** -pH + 10 ** -(14 - pH) + bg_M)
    kap_m = np.sqrt(2 * F ** 2 * c / (EPS * R * T))
    return -1e3 * (R * T * (gA + gB) + 8 * c * R * T / kap_m * (np.cosh(phi / 2) - 1))


say(f"K_A = {KA*100:.3f} cm, K_B = {KB*100:.3f} cm (Henry constants of the impurity ions; our PFOA K0 is 0.006-0.007 cm)")
say()
say("=" * 118)
say("1. BUBBLE CALIBRATION: CURRENT MODEL (CR) AGAINST THE IMPURITY MODEL, SAME DATA.  chi2 by block")
say("=" * 118)
say(f"{'member':16s}{'model':10s}{'parameters':46s}{'n':>4s}{'chi2 zeta':>10s}{'chi2 Ca':>9s}{'iep':>6s}{'psi 1/10/100 mM pH7':>22s}{'psi 100 mM pH5.6':>17s}{'charge/nm2':>11s}")
FIT = {}
for mn, sets in MEMBERS.items():
    p, bg = cal_cr(sets); q, bgq = cal_im(sets)
    FIT[mn] = (p, q)
    for name, zf, b, par in (("CR", zcr(p), bg, f"sites {p['Ns']*6.022e5:.4f}/nm2 lgKOH {np.log10(p['Koh']):.2f} lgKH {np.log10(p['Kh']):.2f}"),
                             ("impurity", zim(q), bgq, f"A {q['cA']*1e6:.0f} nM pKa {q['pKa']:.2f}  B {q['cB']*1e6:.1f} nM")):
        r = parts(zf, sets, b)
        n = (sum(solve_i(7.0, q, nacl_M=1e-3)[2:][:1]) - solve_i(7.0, q, nacl_M=1e-3)[3]) * NA * 1e-18 if name == "impurity" else \
            native(solve(7.0, p, nacl_M=1e-3)[1], 7.0, p) / F * NA * 1e-18
        say(f"{mn:16s}{name:10s}{par:46s}{len(r['zeta']):4d}{np.sum(r['zeta']**2):10.1f}{np.sum(r['ca']**2):9.1f}{np.sum(r['iep']**2):6.1f}"
            f"{' / '.join(f'{zf(7.0, nacl_M=c):.0f}' for c in (1e-3, 1e-2, 1e-1)):>22s}{zf(5.6, nacl_M=0.1):17.0f}{n:11.4f}")
say("   data: Yang pH 7: -34 / -27 / -18; Yang pH 5.6 at 100 mM: -12.  charge/nm2 = net negative charge at pH 7, 1 mM NaCl.")
say("   the impurity model was not fitted to the Ca shifts (it has no Ca term); its chi2 Ca is what screening alone gives (9 points).")

say()
say("=" * 118)
say("2. BLIND PFAS TESTS (K0 refitted on Lyu's six points only) AND PREDICTIONS AT 1 ug/L")
say("=" * 118)
say(f"{'member':16s}{'model':10s}{'K0 cm':>8s}{'AICc':>6s}{'pH5':>6s}{'pH6':>6s}{'pH8':>6s}{'Na10/1.5':>9s}{'Na30/1.5':>9s}"
    f"{'CaNa1.5':>8s}{'CaNa10':>7s}{'CaNa30':>7s}{'chi2':>7s}{'chi2Na':>7s} | {'pH7: .1/10/100 vs 1 mM':>24s}{'pH5.6: 10/100':>15s}{'5.6/7':>6s}{'Ca/Na':>6s}")
say(f"{'observed':40s}{kobs[5]/kobs[7]:6.2f}{kobs[6]/kobs[7]:6.2f}{kobs[8]/kobs[7]:6.2f}" +
    f"{li_k[RAT[0][1]]/li_k[RAT[0][2]]:9.2f}{li_k[RAT[1][1]]/li_k[RAT[1][2]]:9.2f}" +
    "".join(f"{li_k[a]/li_k[b]:{w}.2f}" for (_, a, b), w in zip(RAT[3:], (8, 7, 7))))
RES = {}
for mn, (p, q) in FIT.items():
    for name, G in (("CR", lambda pH, p=p, **kw: solve(pH, p, **kw)[2]), ("impurity", lambda pH, q=q, **kw: solve_i(pH, q, **kw)[1])):
        b = blind(G); RES[(name, mn)] = b
        say(f"{mn:16s}{name:10s}{b['K0']*100:8.4f}{b['aicc']:6.1f}{b['ph'][0]:6.2f}{b['ph'][1]:6.2f}{b['ph'][2]:6.2f}{b['rv'][0]:9.2f}{b['rv'][1]:9.2f}"
            f"{b['rv'][3]:8.2f}{b['rv'][4]:7.2f}{b['rv'][5]:7.2f}{b['c2']:7.1f}{b['c2na']:7.1f} | "
            f"{' / '.join(f'{a:.2f}' for a in b['p7']):>24s}{' / '.join(f'{a:.2f}' for a in b['p5']):>15s}{b['pH1']:6.2f}{b['ca']:6.2f}")
say("   reference: A AICc 20.3, Li chi2 81 (NaCl part 34); B Li chi2 241")
say("   registered now: pH7 10/1 2.4-3.2, 100/1 3.7-5.2; pH5.6 10/1 1.3-2.1, 100/1 1.5-2.8; 5.6/7 1.35-3.3; Ca/Na 1.1-4.7")

# self-check: the CR branch must reproduce interface_ensemble.py (E1: Li 1.75, 2.10; AICc 14.2; pH 7 anion 2.61, 3.68)
e1 = RES[("CR", "E1 Creux")]
assert abs(e1["rv"][0] - 1.75) < 0.02 and abs(e1["rv"][1] - 2.10) < 0.02 and abs(e1["aicc"] - 14.2) < 0.1, e1
assert abs(e1["p7"][1] - 2.61) < 0.03 and abs(e1["p7"][2] - 3.68) < 0.04, e1

say()
say("=" * 118)
say("3. SURFACE TENSION THE IMPURITY CHARGE IMPLIES (mN/m), SAME QUANTITIES AS beyond_mean_field.py Sec. 5")
say("=" * 118)
say(f"{'member':16s}{'10 mM NaCl: pH 3 -> 5, 7, 9, 11':>34s}{'NaOH only: pH 7 -> 13':>23s}{'pH 5.8: water -> 1, 10, 100 mM NaCl':>38s}{'pH 7: same':>24s}")
for mn, (p, q) in FIT.items():
    a = [dgam_i(pH, q, nacl_M=1e-2) - dgam_i(3.0, q, nacl_M=1e-2) for pH in (5, 7, 9, 11)]
    b = dgam_i(13.0, q) - dgam_i(7.0, q, bg_M=2.5e-6)
    c58 = [dgam_i(5.8, q, nacl_M=c, bg_M=2e-6) - dgam_i(5.8, q, bg_M=2e-6) for c in (1e-3, 1e-2, 1e-1)]
    c7 = [dgam_i(7.0, q, nacl_M=c, bg_M=2e-6) - dgam_i(7.0, q, bg_M=2e-6) for c in (1e-3, 1e-2, 1e-1)]
    say(f"{mn:16s}{' / '.join(f'{v:.2f}' for v in a):>34s}{b:23.2f}{' / '.join(f'{v:.2f}' for v in c58):>38s}{' / '.join(f'{v:.2f}' for v in c7):>24s}")
say("   current model, for comparison: pH 3 -> 11 at 10 mM: -1.1 to -1.7; NaOH only pH 7 -> 13: -1.4 to -2.5; pH 7 water -> 1 mM: -0.16 to -0.27")
say("   literature: Jones-Ray minimum about -0.01 near 1 mM (as quoted by Uematsu, Chida, Matsubara 2018); neutral AH is taken as not surface-active here")

say()
say("=" * 118)
say("4. DECISION RULE: IF THE TRUTH IS THE IMPURITY MODEL, WHAT DO THE REGISTERED FAMILIES SAY?  (pH 7 + 5.6, 5 replicates)")
say("=" * 118)
pw = {"__file__": os.path.join(HERE, "power_pfoa_only.py"), "__name__": "pw"}
exec(open(pw["__file__"], encoding="utf-8").read().split("rng = np.random.default_rng(23)")[0], pw)
phs = (7.0, 5.6)
G_C = np.array([pw["vec"](g, phs) for g in pw["CGRID"]]); G_B = np.array([pw["vec"](g, phs) for g in pw["BGRID"]])
rng_ = np.random.default_rng(23)


def assign(t, se, nsim=4000):
    Y = t[None, :] + rng_.normal(0, se, (nsim, len(t)))
    ss = lambda G: np.sum(((Y[:, None, :] - G[None, :, :]) - (Y[:, None, :] - G[None, :, :]).mean(2, keepdims=True)) ** 2, 2).min(1)
    aA, aB, aC = np.sum((Y - Y.mean(1, keepdims=True)) ** 2, 1) / se ** 2 + 2, ss(G_B) / se ** 2 + 4, ss(G_C) / se ** 2 + 6
    dec = np.where(np.minimum(aB, aC) < aA - 4, np.where(aB < aC, 1, 2), 0)
    return [np.mean(dec == i) for i in range(3)]


say("Fraction assigned A / B / C at noise 0.15 and 0.25 log10.")
for name in ("CR", "impurity"):
    for mn in MEMBERS:
        t = pw["vec"](RES[(name, mn)]["sh"], phs)
        f1, f2 = assign(t, 0.15 / np.sqrt(5)), assign(t, 0.25 / np.sqrt(5))
        say(f"   {name:10s}{mn:16s} noise 0.15: {f1[0]:.3f} / {f1[1]:.3f} / {f1[2]:.3f}     noise 0.25: {f2[0]:.3f} / {f2[1]:.3f} / {f2[2]:.3f}")

open(os.path.join(HERE, "results_impurity_charge.txt"), "w", encoding="utf-8").write("\n".join(OUT))
