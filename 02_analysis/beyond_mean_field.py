"""
Beyond-mean-field checks on the charge-regulated (CR) interface, picture C, before the protocol is frozen.

The CR model is mean-field: smeared surface charge, concentrations for activities, no ion self-energy.
model_build_regulated_interface.md Sec. 6 lists what it cannot explain (salt response at pH 5.6 too weak, calcium
advantage lasting too long, potential too low at 100 mM) and names Cl- adsorption as an untested candidate.
Three additions, each tested the same way as the Stern layer and heterogeneity were (refit bubbles, then blind PFAS):

  S  self-energy. An ion near air has an image charge of the same sign, and salt screens it (Onsager-Samaras):
       W_image/kT = (l_B / 4z) exp(-2 kappa z)   ->  surface ion gains  g = (l_B/4z)(1 - e^(-2 kappa z)),  g -> l_B kappa/2 at z = 0
     Bulk ions get the Davies activity coefficient gamma_1 (unit charge), gamma_1^4 for Ca2+.
       PFOA (measured as concentration):   K0   -> K0   * e^g
       OH-, H+ on a site (pH = activity):  K    -> K    * e^g / gamma_1
       Ca2+ on an OH- site (-1 -> +1):     K_Ca -> K_Ca * gamma_1^4          (surface terms cancel)
     No new fitted parameter. z = head depth below the surface (0 = upper bound; MD task M2 gives it).
  D  discrete surface charges. Mean field charges the test ion the average potential n*int(u) d2r. For ions scattered
     at density n the exact low-density result is n*int(1 - e^(-u)) d2r, so like charges adsorb more by
       exp(n D),  D(kappa) = int (u - 1 + e^(-u)) 2 pi r dr,   u = 2 l_B e^(-kappa r)/r   (2 = image at the air side)
     Applied to PFOA- and OH- against the negative surface ions (OH- sites + adsorbed PFOA). No new parameter.
     shortcut: second-virial level with a linear pair potential, and attractive pairs (Ca, H+, cationic PFAS) are left
     at mean field; upgrade to a 2D integral-equation or MC treatment if D ever decides a result.
  Cl Henry-law adsorption of Cl-:  Gamma_Cl = K_Cl c_Cl e^(-phi0).  One new parameter, K_Cl (a length; MD task M3
     gives the same integral, K_Cl = int(e^(-W/kT) - 1) dz).

Run: python beyond_mean_field.py -> results_beyond_mean_field.txt
"""
import os
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(HERE, "regulated_interface.py"), encoding="utf-8").read().split('say("=" * 100)')[0])
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


NA = 6.022e23
LBN = F ** 2 / (4 * np.pi * EPS * R * T * NA) * 1e9                       # Bjerrum length, nm
kap = lambda I_M: np.sqrt(2 * F ** 2 * 1000 * I_M / (EPS * R * T)) * 1e-9  # 1/nm
lng1 = lambda I: -2.303 * 0.51 * (np.sqrt(I) / (1 + np.sqrt(I)) - 0.3 * I)  # Davies, unit charge
gimg = lambda k, z: LBN * k / 2 if z == 0 else LBN / (4 * z) * (1 - np.exp(-2 * k * z))

_ka = np.logspace(-4.5, 1.5, 80)


def _dint(k):
    def f(s):
        t = np.exp(s); u = np.exp(-k * t) / t
        return (u - 1 + np.exp(-u)) * t * t
    return 2 * np.pi * quad(f, -25, np.log(60 / k), limit=400, epsabs=1e-10, epsrel=1e-10)[0]


_D = np.array([_dint(k) for k in _ka])
Dcorr = lambda k: (2 * LBN) ** 2 * np.interp(np.log(k * 2 * LBN), np.log(_ka), _D)   # nm2


def solve2(pH, p, v, nacl_M=0.0, cacl2_M=0.0, bg_M=0.0, C=0.0, K0=0.0):
    """returns phi0 (= zeta, no Stern layer), Gamma_PFAS (mol/m2), n_neg (surface anions per nm2), Gamma_Cl (mol/m2)"""
    acid = 10 ** -pH + 10 ** -(14 - pH) + bg_M
    I_M = nacl_M + 3 * cacl2_M + acid
    ions = [(+1, 1000 * (nacl_M + acid) + C), (-1, 1000 * (nacl_M + 2 * cacl2_M + acid) + C)]
    if cacl2_M > 0:
        ions.append((+2, 1000 * cacl2_M))
    k = kap(I_M)
    g = gimg(k, v.get("z", 0.0)) if v.get("S") else 0.0
    lg = lng1(I_M) if v.get("S") else 0.0
    fS, fCa, fP = np.exp(g - lg), np.exp(4 * lg), np.exp(g)
    Dk = Dcorr(k) if v.get("D") else 0.0
    KCl, cCl = v.get("KCl", 0.0), ions[1][1]

    def state(phi, nD):
        xoh = p["Koh"] * 10 ** -(14 - pH) * np.exp(-phi) * fS * np.exp(nD)
        xh = p["Kh"] * 10 ** -pH * np.exp(phi) * fS
        xca = p["Kca"] * cacl2_M * np.exp(2 * phi) * fCa
        den = 1 + xoh * (1 + xca) + xh
        gcl = KCl * cCl * np.exp(-phi)
        x = K0 * C * np.exp(-phi) * fP * np.exp(nD)
        gam = x / (1 + x / GM)
        return F * p["Ns"] * (xoh * (1 - xca) - xh) / den + F * gcl + F * gam, gam, (p["Ns"] * xoh / den + gam) * NA * 1e-18, gcl

    def sig_d(phi):
        s2 = 2 * EPS * R * T * sum(c * np.expm1(z * phi) for z, c in ions)
        return np.sqrt(max(s2, 0.0)) * np.sign(phi)

    nD = 0.0
    for _ in range(30 if Dk else 1):
        phi = brentq(lambda f: sig_d(f) - state(f, nD)[0], -20, 25, xtol=1e-12, rtol=1e-12)
        _, gam, n, gcl = state(phi, nD)
        if abs(n * Dk - nD) < 1e-6:
            break
        nD = n * Dk
    return phi, gam, n, gcl


zeta2 = lambda pH, p, v, **kw: -KT * solve2(pH, p, v, **kw)[0]


def K2(p, v, cmg, na_mM, K0, pH=7.0, ca_M=0.0):
    C = cmg / MW
    return solve2(pH, p, v, nacl_M=na_mM / 1000, cacl2_M=ca_M, bg_M=2.5e-6, C=C, K0=K0)[1] / C * 100


def resid2(x, sets, v):
    p, bgC = unpack(x)
    r = []
    if "creux" in sets:
        for pH, rows in CREUX.items():
            r += [(zeta2(pH, p, v, nacl_M=c, bg_M=bgC) - z) / SD for c, z in rows]
    if "yang" in sets:
        for pH, rows in YANG.items():
            r += [(zeta2(pH, p, v, nacl_M=c) - z) / SD for c, z in rows]
    if "taka" in sets:
        r += [(zeta2(5.8, p, v, nacl_M=c, bg_M=2e-6) - z) / SD for c, z in TAKA]
    if "naj" in sets:
        r += [(zeta2(pH, p, v, nacl_M=1e-2) - z) / SD for pH, z in NAJ]
    for pH, ca, d in YCA:
        r.append((zeta2(pH, p, v, nacl_M=1e-2, cacl2_M=ca) - zeta2(pH, p, v, nacl_M=1e-2) - d) / SDCA)
    r.append(zeta2(2.4, p, v, nacl_M=1e-4) / 3.0)
    return np.array(r)


def dgamma(pH, p, v, nacl_M=0.0, bg_M=0.0):
    """mN/m. Surface tension change caused by the charged layer, relative to a site-free neutral surface:
    -RT [Ns ln(1 + x_OH + x_H) + Gamma_Cl] - (8 c RT / kappa)(cosh(phi/2) - 1). Its derivatives give the Gibbs equation.
    Mean-field variants only (v = {} or {'KCl': ...}); ion depletion (the +1.6 to +2.1 mN/m per M of NaCl) is not in it."""
    phi, _, _, gcl = solve2(pH, p, v, nacl_M=nacl_M, bg_M=bg_M)
    c = 1000 * (nacl_M + 10 ** -pH + 10 ** -(14 - pH) + bg_M)
    xoh = p["Koh"] * 10 ** -(14 - pH) * np.exp(-phi); xh = p["Kh"] * 10 ** -pH * np.exp(phi)
    kap_m = np.sqrt(2 * F ** 2 * c / (EPS * R * T))
    return -1e3 * (R * T * (p["Ns"] * np.log(1 + xoh + xh) + gcl) + 8 * c * R * T / kap_m * (np.cosh(phi / 2) - 1))


ALL = ("creux", "yang", "taka", "naj")
MEMBERS = {"E1 Creux": ("creux",), "E2 Yang": ("yang",), "E3 Taka+Najafi": ("taka", "naj"), "E4 all labs": ALL}
VAR = {"MF (current model)": {}, "S z=0": {"S": 1, "z": 0.0}, "S z=0.3 nm": {"S": 1, "z": 0.3}, "D": {"D": 1},
       "S+D z=0": {"S": 1, "z": 0.0, "D": 1}, "S+D z=0.3": {"S": 1, "z": 0.3, "D": 1}, "Cl 0.3 nm (fixed)": {"KCl": 0.3e-9}, "Cl (K_Cl fitted)": {"fitCl": 1}}
free = [0, 1, 2, 3, 6]
STARTS = ([-7.4, 8.5, 0.5, 3.3, 1.0, 4.0, -3.6], [-6.5, 7.0, 0.5, 3.3, 1.0, 4.0, -4.5], [-7.8, 10.0, 0.5, 3.3, 1.0, 4.0, -5.0])


def calibrate(sets, v):
    best = None
    fitcl = v.get("fitCl")
    for x0 in STARTS:
        x0 = np.array(x0)
        for lcl in ((-9.5, -11.0) if fitcl else (None,)):
            def f(xf):
                x = x0.copy(); x[free] = xf[:5]
                return resid2(x, sets, dict(v, KCl=10 ** xf[5]) if fitcl else v)
            lo, hi, s0 = list(LB[free]), list(UB[free]), list(np.clip(x0[free], LB[free] + 1e-6, UB[free] - 1e-6))
            if fitcl:
                lo.append(-13.0); hi.append(-8.0); s0.append(lcl)        # K_Cl 1e-4 to 10 nm
            s = least_squares(f, s0, bounds=(lo, hi))
            if best is None or s.cost < best[1]:
                x = x0.copy(); x[free] = s.x[:5]
                best = (x, s.cost, dict(v, KCl=10 ** s.x[5]) if fitcl else v)
    return best


def blind(p, v):
    r = minimize_scalar(lambda lk: sum(((np.log10(K2(p, v, c, s, 10 ** lk)) - np.log10(k)) / sd) ** 2 for c, s, k, sd in DATA),
                        bounds=(-6, -1), method="bounded")
    K0 = 10 ** r.x
    kp = {pH: K2(p, v, 1.0, 10.0, K0, pH=pH) for pH, *_ in PHT}
    pr = {}
    for salt, I in LI:
        C = 6.8e-3 / MW
        pr[(salt, I)] = solve2(5.6, p, v, nacl_M=I / 1000 if salt == "NaCl" else 0.0, cacl2_M=I / 3000 if salt == "CaCl2" else 0.0,
                               bg_M=2.5e-6, C=C, K0=K0)[1] / C * 100
    rv = [pr[a] / pr[b] for _, a, b in RAT]
    dev = [((np.log10(q) - np.log10(li_k[a] / li_k[b])) / 0.08) ** 2 for q, (_, a, b) in zip(rv, RAT)]
    t = 1e-3                                                         # 1 ug/L, the experiment's concentration
    k7 = {I: K2(p, v, t, I, K0) for I in (0.1, 1, 10, 100)}
    k5 = {I: K2(p, v, t, I, K0, pH=5.6) for I in (0.1, 1, 10, 100)}
    ca = K2(p, v, t, 0.0, K0, ca_M=1e-3 / 3) / k7[1]
    return dict(K0=K0, aicc=aicc(r.fun, 1), ph=[kp[5] / kp[7], kp[6] / kp[7], kp[8] / kp[7]], rv=rv, c2=sum(dev), c2na=sum(dev[:2]),
                p7=[k7[0.1] / k7[1], k7[10] / k7[1], k7[100] / k7[1]], p5=[k5[10] / k5[1], k5[100] / k5[1]], pH1=k5[1] / k7[1], ca=ca,
                sh={7.0: np.log10([k7[I] / k7[1] for I in (0.1, 1, 10, 100)]), 5.6: np.log10([k5[I] / k7[1] for I in (0.1, 1, 10, 100)])})


say(f"Bjerrum length {LBN:.3f} nm.  Size of each correction to ln K for a trace anion (pH-independent parts):")
say(f"{'I (mM)':>8s}{'1/kappa nm':>11s}{'gamma_1':>9s}{'g z=0':>8s}{'g z=0.3':>9s}{'g z=0.6':>9s}{'D nm2':>8s}{'n D at 0.02/nm2':>17s}")
for I in (1e-4, 1e-3, 1.5e-3, 1e-2, 3e-2, 1e-1):
    k = kap(I)
    say(f"{I*1000:8.1f}{1/k:11.2f}{np.exp(lng1(I)):9.3f}{gimg(k,0):8.3f}{gimg(k,0.3):9.3f}{gimg(k,0.6):9.3f}{Dcorr(k):8.1f}{0.02*Dcorr(k):17.3f}")
say("   S raises K with salt (e^g); D raises K most at LOW salt (e^(nD)), so D weakens the salt effect.")

say()
say("=" * 110)
say("1. BUBBLE CALIBRATION PER VARIANT AND MEMBER (no PFAS data).  chi2 on the member's own points + Ca shifts + iep")
say("=" * 110)
say(f"{'variant':20s}{'member':16s}{'sites/nm2':>10s}{'lgKOH':>7s}{'lgKH':>6s}{'lgKCa':>7s}{'K_Cl nm':>9s}{'chi2':>8s}{'psi 1/10/100 mM pH7':>22s}"
    f"{'psi 100 mM pH5.6':>17s}{'q slope':>8s}{'DW pH5.8':>9s}")
FIT = {}
for vn, v in VAR.items():
    for mn, sets in MEMBERS.items():
        x, cost, vv = calibrate(sets, v)
        p, _ = unpack(x)
        FIT[(vn, mn)] = (p, vv)
        psi = [zeta2(7.0, p, vv, nacl_M=c) for c in (1e-3, 1e-2, 1e-1)]
        cs = [1e-4, 1e-3, 1e-2, 1e-1]
        q = [np.sqrt(c) * np.sinh(solve2(7.0, p, vv, nacl_M=c)[0] / 2) for c in cs]
        say(f"{vn:20s}{mn:16s}{p['Ns']*6.022e5:10.4f}{x[1]:7.2f}{x[2]:6.2f}{x[3]:7.2f}{vv.get('KCl',0)*1e9:9.4f}{2*cost:8.1f}"
            f"{' / '.join(f'{a:.0f}' for a in psi):>22s}{zeta2(5.6, p, vv, nacl_M=0.1):17.0f}{np.polyfit(np.log(cs), np.log(q), 1)[0]:8.2f}"
            f"{zeta2(5.8, p, vv, bg_M=2e-6):9.0f}")
say("   data: Yang pH 7: -34 / -27 / -18; Yang pH 5.6 at 100 mM: -12; charge slope (0.1-100 mM) ~0.34; distilled water pH 5.8: -37 (Takahashi)")

say()
say("=" * 110)
say("2. BLIND PFAS TESTS (K0 refitted on Lyu's six points only) AND PREDICTIONS AT 1 ug/L")
say("=" * 110)
say(f"{'variant':20s}{'member':16s}{'K0 cm':>8s}{'AICc':>6s}{'pH5':>6s}{'pH6':>6s}{'pH8':>6s}{'Na10/1.5':>9s}{'Na30/1.5':>9s}"
    f"{'CaNa1.5':>8s}{'CaNa10':>7s}{'CaNa30':>7s}{'chi2':>7s}{'chi2Na':>7s} | {'pH7: .1/10/100 vs 1 mM':>24s}{'pH5.6: 10/100':>15s}{'5.6/7':>6s}{'Ca/Na':>6s}")
say(f"{'observed':36s}{'':14s}{kobs[5]/kobs[7]:6.2f}{kobs[6]/kobs[7]:6.2f}{kobs[8]/kobs[7]:6.2f}" +
    f"{li_k[RAT[0][1]]/li_k[RAT[0][2]]:9.2f}{li_k[RAT[1][1]]/li_k[RAT[1][2]]:9.2f}" +
    "".join(f"{li_k[a]/li_k[b]:{w}.2f}" for (_, a, b), w in zip(RAT[3:], (8, 7, 7))))
RES = {}
for (vn, mn), (p, vv) in FIT.items():
    b = blind(p, vv); RES[(vn, mn)] = b
    say(f"{vn:20s}{mn:16s}{b['K0']*100:8.4f}{b['aicc']:6.1f}{b['ph'][0]:6.2f}{b['ph'][1]:6.2f}{b['ph'][2]:6.2f}{b['rv'][0]:9.2f}{b['rv'][1]:9.2f}"
        f"{b['rv'][3]:8.2f}{b['rv'][4]:7.2f}{b['rv'][5]:7.2f}{b['c2']:7.1f}{b['c2na']:7.1f} | "
        f"{' / '.join(f'{a:.2f}' for a in b['p7']):>24s}{' / '.join(f'{a:.2f}' for a in b['p5']):>15s}{b['pH1']:6.2f}{b['ca']:6.2f}")
say("   reference: A AICc 20.3, Li chi2 81 (NaCl part 34); B Li chi2 241")

# self-check: the MF variant must reproduce interface_ensemble.py (E1: Li 1.75, 2.10; AICc 14.2; pH 7 anion 2.61, 3.68)
e1 = RES[("MF (current model)", "E1 Creux")]
assert abs(e1["rv"][0] - 1.75) < 0.02 and abs(e1["rv"][1] - 2.10) < 0.02 and abs(e1["aicc"] - 14.2) < 0.1, e1
assert abs(e1["p7"][1] - 2.61) < 0.03 and abs(e1["p7"][2] - 3.68) < 0.04, e1

say()
say("=" * 110)
say("3. SUMMARY PER VARIANT (range over E1-E4)")
say("=" * 110)
say(f"{'variant':20s}{'bubble chi2 E4':>15s}{'Lyu AICc':>12s}{'Li chi2':>10s}{'Li chi2 NaCl':>13s}{'pH7 10/1':>12s}{'pH7 100/1':>12s}{'pH5.6 10/1':>12s}"
    f"{'pH5.6 100/1':>12s}{'5.6/7 @1mM':>12s}{'Ca/Na 1 mM':>12s}")
rng = lambda a: f"{min(a):.2f}-{max(a):.2f}"
for vn, v in VAR.items():
    rs = [RES[(vn, mn)] for mn in MEMBERS]
    p4, v4 = FIT[(vn, "E4 all labs")]
    x4 = np.array([np.log10(p4["Ns"]), np.log10(p4["Koh"]), np.log10(p4["Kh"]), np.log10(p4["Kca"]), 1.0, 4.0, -3.5])
    say(f"{vn:20s}{'':15s}{min(r['aicc'] for r in rs):6.1f}-{max(r['aicc'] for r in rs):<5.1f}{min(r['c2'] for r in rs):5.0f}-{max(r['c2'] for r in rs):<4.0f}"
        f"{min(r['c2na'] for r in rs):7.1f}-{max(r['c2na'] for r in rs):<5.1f}{rng([r['p7'][1] for r in rs]):>12s}{rng([r['p7'][2] for r in rs]):>12s}"
        f"{rng([r['p5'][0] for r in rs]):>12s}{rng([r['p5'][1] for r in rs]):>12s}{rng([r['pH1'] for r in rs]):>12s}{rng([r['ca'] for r in rs]):>12s}")
say("   registered now (lab sheet): pH7 10/1 2.4-3.2, 100/1 3.7-5.2; pH5.6 10/1 1.3-2.1, 100/1 1.5-2.8; 5.6/7 1.35-3.3; Ca/Na 1.1-4.7")

say()
say("=" * 110)
say("4. CHLORIDE: WHAT THE BUBBLE FIT WANTS AGAINST WHAT THE SURFACE TENSION OF NaCl ALLOWS")
say("=" * 110)
STI = (1.6, 2.1)   # mN/m per mol/L, NaCl surface tension increment [verify: from memory, see findings file]
say("Gibbs, high salt (phi -> 0): adsorbed Cl- plus its Na+ in the diffuse layer give  d(gamma)/dc = -RT K_Cl.")
say(f"   so each 1 nm of K_Cl lowers the increment by {R*T*1e-9*1e3*1e3:.2f} mN/m per mol/L; measured total is +{STI[0]} to +{STI[1]}.")
say(f"   with K_Cl = 0 the measured increment equals an ion-free layer of {STI[0]*1e-6/(2*R*T)*1e9:.2f} to {STI[1]*1e-6/(2*R*T)*1e9:.2f} nm (both ions).")
say("Exact model value (not the phi -> 0 limit): surface tension change from 2.5 uM background to 0.1 and 1 M NaCl, pH 7,")
say("   and the ion-free layer the solution would then need on top to give the measured increment.")
say(f"{'member':16s}{'K_Cl nm':>9s}{'well, 0.3 nm wide (kT)':>24s}{'Gamma_Cl/nm2 10, 100 mM':>25s}{'OH- sites/nm2':>14s}{'model dgamma 0.1 M, 1 M':>26s}{'ion-free layer needed (nm)':>28s}")
for vn in ("MF (current model)", "Cl 0.3 nm (fixed)", "Cl (K_Cl fitted)"):
    for mn in MEMBERS:
        p, vv = FIT[(vn, mn)]
        kc = vv.get("KCl", 0.0) * 1e9
        gc = [solve2(7.0, p, vv, nacl_M=c)[3] * NA * 1e-18 for c in (1e-2, 1e-1)]
        dg = [dgamma(7.0, p, vv, nacl_M=c, bg_M=2.5e-6) - dgamma(7.0, p, vv, bg_M=2.5e-6) for c in (0.1, 1.0)]
        need = [(STI[i] * 1.0 - dg[1]) * 1e-3 / (2 * R * T * 1000) * 1e9 for i in (0, 1)]
        say(f"{vn[:10]:11s}{mn[:5]:5s}{kc:9.4f}{-np.log(1 + kc / 0.3):24.2f}{gc[0]:16.4f}, {gc[1]:.4f}{p['Ns']*6.022e5:14.4f}"
            f"{dg[0]:15.2f}, {dg[1]:.2f}{need[0]:19.2f} to {need[1]:.2f}")
say("MD check for task M3 (same Gibbs relation): the Na+ and Cl- profile integrals K = int(e^(-W/kT) - 1) dz must sum to")
say(f"   K_Na + K_Cl = -{STI[0]*1e-6/(R*T)*1e9:.2f} to -{STI[1]*1e-6/(R*T)*1e9:.2f} nm, or the force field misses the surface tension of NaCl solutions.")

say()
say("=" * 110)
say("5. THE SURFACE TENSION THE CURRENT MODEL ITSELF IMPLIES (Gibbs / Lippmann check on the native charge)")
say("=" * 110)
say("Any equilibrium charge carried by H+/OH- obeys  d(gamma)/d(pH) = -2.303 RT Gamma_charge  once the sites are full.")
say(f"{'member':16s}{'sites/nm2':>10s}{'mN/m per pH unit':>18s}{'10 mM NaCl: pH 3 -> 5, 7, 9, 11':>34s}{'NaOH only: pH 7 -> 13':>23s}"
    f"{'pH 5.8: water -> 1, 10, 100 mM NaCl':>38s}{'pH 7: same':>24s}")
for mn in MEMBERS:
    p, vv = FIT[("MF (current model)", mn)]
    a = [dgamma(pH, p, {}, nacl_M=1e-2) - dgamma(3.0, p, {}, nacl_M=1e-2) for pH in (5, 7, 9, 11)]
    b = dgamma(13.0, p, {}) - dgamma(7.0, p, {}, bg_M=2.5e-6)
    c58 = [dgamma(5.8, p, {}, nacl_M=c, bg_M=2e-6) - dgamma(5.8, p, {}, bg_M=2e-6) for c in (1e-3, 1e-2, 1e-1)]
    c7 = [dgamma(7.0, p, {}, nacl_M=c, bg_M=2e-6) - dgamma(7.0, p, {}, bg_M=2e-6) for c in (1e-3, 1e-2, 1e-1)]
    say(f"{mn:16s}{p['Ns']*6.022e5:10.4f}{-2.303*R*T*p['Ns']*1e3:18.2f}{' / '.join(f'{q:.2f}' for q in a):>34s}{b:23.2f}"
        f"{' / '.join(f'{q:.2f}' for q in c58):>38s}{' / '.join(f'{q:.2f}' for q in c7):>24s}")
say("   to compare with [verify, not read here]: surface tension of water reported flat with pH (Beattie 2014);")
say("   the Jones-Ray minimum near 1 mM salt is about -0.01 to -0.02 mN/m; salts add +1.6 to +2.1 mN/m per mol/L by depletion.")

say()
say("=" * 110)
say("6. DOES THE REGISTERED DECISION RULE STILL WORK IF THE TRUTH HAS THESE TERMS?  (pH 7 + 5.6, 5 replicates, 40 runs)")
say("=" * 110)
say("Fitted families exactly as registered (power_pfoa_only.py): A flat; B power law; C = mean-field members x charge scale.")
say("Truth = each variant x member at 1 ug/L. Fraction assigned A / B / C at noise 0.15 and 0.25 log10.")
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


for vn in VAR:
    if vn.startswith("Cl (K_Cl"):
        continue
    for mn in MEMBERS:
        t = pw["vec"](RES[(vn, mn)]["sh"], phs)
        f1, f2 = assign(t, 0.15 / np.sqrt(5)), assign(t, 0.25 / np.sqrt(5))
        say(f"   {vn:20s}{mn:16s} noise 0.15: {f1[0]:.3f} / {f1[1]:.3f} / {f1[2]:.3f}     noise 0.25: {f2[0]:.3f} / {f2[1]:.3f} / {f2[2]:.3f}")

open(os.path.join(HERE, "results_beyond_mean_field.txt"), "w", encoding="utf-8").write("\n".join(OUT))
