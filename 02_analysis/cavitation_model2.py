"""
Model 2: how much PFAS a hydrodynamic-cavitation bubble carries to its collapse (2026-11-17).

Model 1 (model_calculator.py) gives the equilibrium adsorption coefficient K_i of a charged, long-lived air-water surface.
Model 2 follows one cavity from a gas nucleus through growth and first collapse and tracks the PFAS on its wall.

Bubble dynamics: Rayleigh-Plesset (the form used by Moholkar & Pandit 1997, AIChE J 43:1641):
    rho (R R'' + 1.5 R'^2) = p_g + p_v - 2 sigma/R - 4 mu R'/R - P_inf(t),   p_g = (P_ref + 2 sigma/R0 - p_v)(R0/R)^(3 kappa)
    P_inf(t): throat pressure p_v, linear recovery to P2 over tau_rec, optional turbulent term dP_T sin(2 pi f_T t) (Moholkar 1997;
    Simpson & Ranade 2019 report turbulent frequencies > 10 kHz seen by cavities).
PFAS transport: advection-diffusion around a moving sphere in the volume coordinate y = (r^3 - R^3)/3, which absorbs the radial flow:
    dC/dt|_y = D d/dy( r^4 dC/dy ),   r = (3y + R^3)^(1/3)            (liquid moles per steradian between y and y+dy = C dy)
    wall: Henry local equilibrium Gamma = K C(y=0); surface moles per steradian Gamma R^2;  d(Gamma R^2)/dt = D R^4 dC/dy|_0
    far field C = C_inf.  Finite volumes, so PFAS is conserved to solver tolerance (checked).
K during the event: K0 (wall uncharged; a fresh wall gains < 1% of its OH- in 1e-4 s, cavitation_loading.py Sec. 2).
Start: "fresh" (Gamma = 0) or "pre-loaded" nucleus (Gamma = K_i C_inf, equilibrated with the charged surface of Model 1).
Checks: (1) fixed large R reproduces Ward-Tordai for a flat Henry surface; (2) conservation; (3) a nucleus at rest stays put.

Also in this script (inputs read from the papers in 01_literature/Kinetics, see 05_findings/cavitation_model2.md):
  B. Campbell et al. 2009 (J Phys Chem A 113:9834) chain-length rates vs diffusion-limited delivery to a fresh wall.
  C. thermal feasibility of headgroup loss (Krusic et al. 2005, J Fluorine Chem 126:1510) at hot-spot temperatures (Suslick 1986).
  D. Kumar et al. 2026 (Chem Eng J Adv 25:101046): what their per-pass PFOS loss implies.
shortcut: spherical, single, isolated bubble; no gas/vapour mass transfer, heat transfer or liquid compressibility (Moholkar's
assumptions); collapse followed only to the first minimum; upgrade to Keller-Miksis with bubble-bubble interaction if a design
number ever depends on the collapse itself.
Run: python cavitation_model2.py -> results_cavitation_model2.txt, fig_cavitation_model2.png
"""
import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from scipy.special import erfcx

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


# ---------------------------------------------------------------- inputs (sources in the findings file)
rho, mu, sig, T0 = 997.8, 9.55e-4, 0.0724, 295.15           # water at 22 C (Kumar 2026 ran at 22 C)
PV = 2640.0                                                   # Pa, vapour pressure at 22 C (steam-table value, not from the papers)
PREF = 1.013e5
KAPPA = 1.4                                                   # adiabatic air during collapse
NA = 6.022e23
D = {"PFOA": 0.49e-9, "PFOS": 0.54e-9, "PFBA": 2.5e-9, "PFHxA": 0.78e-9, "PFBS": 1.1e-9, "PFHxS": 0.45e-9}   # Schaefer 2019, ~20 C
MW = {"PFOA": 414.07, "PFOS": 500.13}
K0_PFOA = 0.0063e-2          # m, Model 1 E4 fitted to Lyu (uncharged-surface constant)
KI_PFOA = {"0.1 mM": 3.4e-6, "1 mM": 12.6e-6, "10 mM": 34.3e-6, "100 mM": 51.7e-6}   # m, Model 1 E4, pH 7 (results_interface_kinetics.txt)


def P_inf(t, P2, tau, dPT=0.0, fT=0.0):
    """dPT is either a constant amplitude (Pa) or a tuple (v_o, u_p, u_turb): Moholkar 1997 recipe, local mean velocity decaying
    linearly from the orifice velocity v_o to the pipe velocity u_p over tau, turbulent pressure amplitude rho u_r u'."""
    x = min(t / tau, 1.0)
    p = PV + (P2 - PV) * x
    if not dPT:
        return p
    if isinstance(dPT, tuple):
        vo, up, ut = dPT
        return p + rho * (vo + (up - vo) * x) * ut * np.sin(2 * np.pi * fT * t)
    return p + dPT * np.sin(2 * np.pi * fT * t)


def rhs_factory(R0, P2, tau, dPT, fT, Dm, K, y):
    pg0 = PREF + 2 * sig / R0 - PV
    yc = 0.5 * (y[1:] + y[:-1])
    dy = np.diff(y)
    vol = np.empty_like(y); vol[0] = 0.5 * dy[0]; vol[1:-1] = 0.5 * (dy[1:] + dy[:-1]); vol[-1] = 0.5 * dy[-1]

    def rhs(t, s):
        R, V = s[0], s[1]
        pg = pg0 * (R0 / R) ** (3 * KAPPA)
        acc = ((pg + PV - 2 * sig / R - 4 * mu * V / R - P_inf(t, P2, tau, dPT, fT)) / rho - 1.5 * V * V) / R
        C = s[2:]
        r4 = (3 * yc + R ** 3) ** (4 / 3)
        F = Dm * r4 * np.diff(C) / dy                       # flux toward larger y is -F; this is D r^4 dC/dy at faces
        dC = np.zeros_like(C)
        dC[1:-1] = (F[1:] - F[:-1]) / vol[1:-1]
        # wall node: capacity K R^2 + half cell; d/dt[(K R^2 + vol0) C0] = F[0]
        cap = K * R * R + vol[0]
        dC[0] = (F[0] - 2 * K * R * V * C[0]) / cap
        dC[-1] = 0.0                                        # far field fixed
        return np.concatenate(([V, acc], dC))
    return rhs, vol


def run(R0, P2, tau, Dm, K, G0, Cinf=1.0, dPT=0.0, fT=0.0, tmax=None, ngrid=300, ymax_um=None, fixedR=False):
    """returns dict with time series and the first violent collapse. C in arbitrary units (linear problem)."""
    tmax = tmax or 3 * tau
    # y grid: log-spaced from 1e-30 m3 up to a volume covering many diffusion lengths at the largest radius we expect
    ymax = ymax_um if ymax_um else 1e-12
    ymin = R0 ** 2 * 1e-9                                  # first cell ~1 nm thick at the nucleus size
    y = np.concatenate(([0.0], np.logspace(np.log10(ymin), np.log10(ymax), ngrid)))
    rhs, vol = rhs_factory(R0, P2, tau, dPT, fT, Dm, K, y)
    C0 = np.full(len(y), Cinf)
    C0[0] = G0 / K if G0 is not None else 0.0
    if fixedR:
        def rhs2(t, s):
            d = rhs(t, s); d[0] = d[1] = 0.0; return d
        f = rhs2
    else:
        f = rhs

    def collapse(t, s):                                   # collapse marker: R falls through 0.2 R0 (the last ~ns of collapse follows)
        return s[0] - 0.2 * R0
    collapse.direction = -1
    collapse.terminal = True
    n = len(y) + 2
    jac = np.zeros((n, n), dtype=bool)
    jac[0, 1] = jac[1, 0] = jac[1, 1] = True
    for i in range(2, n):
        jac[i, i] = True; jac[i, 0] = True; jac[i, 1] = True
        if i > 2: jac[i, i - 1] = True
        if i < n - 1: jac[i, i + 1] = True
    sol = solve_ivp(f, (0, tmax), np.concatenate(([R0, 0.0], C0)), method="BDF", jac_sparsity=jac, rtol=1e-7, atol=1e-10,
                    events=None if fixedR else collapse, dense_output=False, max_step=tau / 200)
    return sol, y, vol


def inventory(sol, y, vol, K):
    R = sol.y[0]; C = sol.y[2:]
    surf = K * R ** 2 * C[0]
    liq = (vol[:, None] * (C - C[-1][None, :])).sum(0)    # excess in liquid relative to far field
    return surf, liq


def first_violent(sol):
    """index of the collapse marker (terminal event), or None if the cavity never fell below 0.2 R0"""
    if sol.t_events and len(sol.t_events[0]):
        return len(sol.t) - 1
    return None


# ================================================================ A. checks
say("=" * 112)
say("A0. NUMERICAL CHECKS")
say("=" * 112)
Rbig = 1e-3
sol, y, vol = run(Rbig, PREF, 1e-3, D["PFOA"], 30e-6, 0.0, tmax=5e-3, fixedR=True, ymax_um=Rbig ** 2 * 3e-4)
surf, liq = inventory(sol, y, vol, 30e-6)
G = surf / Rbig ** 2
for tt in (1e-5, 1e-4, 1e-3, 5e-3):
    i = int(np.argmin(abs(sol.t - tt)))
    wt = 1 - erfcx(np.sqrt(D["PFOA"] * sol.t[i]) / 30e-6)
    say(f"   flat Henry surface, K = 30 um, t = {sol.t[i]:.1e} s: model Gamma/(K C) = {G[i]/30e-6:.5f}, Ward-Tordai {wt:.5f}")
mass = surf + liq
say(f"   PFAS bookkeeping (surface + liquid excess) at end: {mass[-1]:.3e} vs initial {mass[0]:.3e} (should be 0 and 0 for a fresh start: the far field supplies it)")

# ================================================================ A. single-bubble runs
say()
say("=" * 112)
say("A. ONE CAVITY FROM NUCLEUS TO FIRST COLLAPSE (PFOA, K0 during the event; inventory in molecules at 1 ug/L)")
say("=" * 112)
Cmol = 1e-3 / MW["PFOA"]                                  # mol/m3 at 1 ug/L
say("   P_inf: throat at p_v, linear recovery to P2 over tau_rec; turbulence dP_T sin(2 pi f_T t) where given.")
say(f"{'R0 um':>6s}{'P2 bar':>7s}{'tau ms':>7s}{'turb':>12s}{'Rmax um':>9s}{'Rmax/R0':>8s}{'t_col us':>9s}{'Rmin um':>8s}"
    f"{'fresh N':>10s}{'pre N0':>9s}{'pre N':>10s}{'2C sqrt(Dt/pi) Amax':>21s}{'Gamma_col/Gmax':>15s}{'T_max K':>9s}")
# Moholkar 1997 turbulence recipe: eddy length l = mean of 0.08 d_o and 0.08 d_pipe; u' = f_T l; f_T and tau from their Table (Fig. 1)
#   Moholkar reference: P2 3 atm, d_o 0.75 in, d_pipe 1.5 in, R0 10 um, f_T 1.492 kHz, 1/tau 0.05185 kHz, Ci = 1 -> v_o = sqrt(2 (P2-pv)/rho)
lM = 0.08 * (0.75 + 1.5) / 2 * 0.0254
voM = np.sqrt(2 * (3.04e5 - PV) / rho)
MOH = dict(P2=3.04e5, tau=1 / 51.85, fT=1492.0, turb=(voM, voM * 0.25, 1492.0 * lM))
#   Kumar 2026 orifice with the same recipe: d_o 200 um, pipe 4 mm, v_o 78.69 m/s, Q 8.9 L/h, P_in 48 bar, P2 ~ 1 bar (Cv 0.032)
Qk = 8.9e-3 / 3600; upk = Qk / (np.pi * 0.002 ** 2); Lrec = 8 * 4e-3
tauK = 2 * Lrec / (78.69 + upk)                              # uniform deceleration over 8 pipe diameters (Moholkar's recovery length)
PM = (48e5 - 1.013e5) * Qk / (rho * Lrec * np.pi * 0.002 ** 2)   # W/kg: all head loss dissipated in the recovery region
lK = 0.08 * (200e-6 + 4e-3) / 2
utK = (PM * lK) ** (1 / 3)                                   # Davies-type relation u' = (P_M l)^(1/3), as Moholkar's eq. 6
fTK = utK / lK
KUM = dict(P2=1.016e5, tau=tauK, fT=fTK, turb=(78.69, upk, utK))
say(f"   Moholkar case: v_o {voM:.1f} m/s, u' {MOH['turb'][2]:.2f} m/s, f_T {MOH['fT']/1e3:.2f} kHz, tau {MOH['tau']*1e3:.1f} ms")
say(f"   Kumar orifice (same recipe, my estimate): tau {tauK*1e3:.2f} ms, P_M {PM:.2e} W/kg, eddy {lK*1e6:.0f} um, u' {utK:.2f} m/s, f_T {fTK/1e3:.1f} kHz,"
    f" turbulent amplitude rho v_o u' = {rho*78.69*utK/1e5:.2f} bar at the orifice")
CASES = []
for R0 in (2e-6, 10e-6):
    CASES.append(("smooth recovery, no turbulence", R0, 1.016e5, tauK, 0.0, 0.0))
CASES.append(("Moholkar ref., no turbulence", 10e-6, MOH["P2"], MOH["tau"], 0.0, 0.0))
CASES.append(("Moholkar ref., turbulence", 10e-6, MOH["P2"], MOH["tau"], MOH["turb"], MOH["fT"]))
for R0 in (1e-6, 2e-6, 5e-6, 10e-6, 20e-6):
    CASES.append(("Kumar orifice", R0, KUM["P2"], KUM["tau"], KUM["turb"], KUM["fT"]))
for R0 in (2e-6, 10e-6):
    CASES.append(("Kumar orifice, u' x2", R0, KUM["P2"], KUM["tau"], (78.69, upk, 2 * utK), 2 * fTK))
say(f"{'case':32s}{'R0 um':>6s}{'Rmax um':>9s}{'Rmax/R0':>8s}{'t_col us':>9s}{'Rmin um':>8s}"
    f"{'fresh N':>9s}{'pre N0':>8s}{'pre N':>9s}{'2C sqrt(Dt/pi) Amax':>20s}{'G_col/Gmax':>11s}")
RES = []
for name, R0, P2, tau, dPT, fT in CASES:
    out = {}
    for start in ("fresh", "pre"):
        G0 = 0.0 if start == "fresh" else KI_PFOA["10 mM"]          # C normalised to C_inf = 1; molecules = x Cmol
        sol, y, vol = run(R0, P2, tau, D["PFOA"], K0_PFOA, G0, Cinf=1.0, dPT=dPT, fT=fT, tmax=1.5 * tau)
        out[start] = (sol, first_violent(sol), inventory(sol, y, vol, K0_PFOA)[0])
    sol, i, surf = out["fresh"]
    R = sol.y[0]
    if i is None:
        say(f"{name:32s}{R0*1e6:6.0f}{R.max()*1e6:9.1f}{R.max()/R0:8.1f}   no collapse below 0.2 R0 within {1.5*tau*1e3:.2f} ms (R at end {R[-1]*1e6:.2f} um, status {sol.status})")
        continue
    imax = int(np.argmax(R[:i + 1])); Rmax, Rmin, tcol = R[imax], R[i], sol.t[i]
    Nf = surf[i] * 4 * np.pi * NA * Cmol
    solp, ip, surfp = out["pre"]
    ip = ip if ip is not None else len(solp.t) - 1
    Np0 = KI_PFOA["10 mM"] * Cmol * 4 * np.pi * R0 ** 2 * NA
    Np = surfp[ip] * 4 * np.pi * NA * Cmol
    est = 2 * Cmol * np.sqrt(D["PFOA"] * tcol / np.pi) * 4 * np.pi * Rmax ** 2 * NA
    Gcol = surfp[ip] * Cmol / Rmin ** 2
    Tmax = float("nan")
    RES.append(dict(name=name, R0=R0, P2=P2, tau=tau, dPT=dPT, Rmax=Rmax, tcol=tcol, Rmin=Rmin, Nf=Nf, Np0=Np0, Np=Np, est=est, sol=sol, solp=solp, i=i, ip=ip))
    say(f"{name:32s}{R0*1e6:6.0f}{Rmax*1e6:9.1f}{Rmax/R0:8.0f}{tcol*1e6:9.1f}{Rmin*1e6:8.3f}"
        f"{Nf:9.0f}{Np0:8.0f}{Np:9.0f}{est:20.0f}{Gcol/4e-6:11.2e}")
say("   fresh N / pre N: PFOA molecules on the wall at the first collapse; pre N0: what the nucleus carried in (K_i at 10 mM, pH 7).")
say("   t_col and Rmin are taken where R falls through 0.2 R0; the remaining collapse lasts ~ns, so the inventory is final. G_col/Gmax is a lower bound on compression.")

# ================================================================ B. Campbell chain length
say()
say("=" * 112)
say("B. CAMPBELL ET AL. 2009: DOES DIFFUSION-LIMITED DELIVERY TO A FRESH WALL EXPLAIN THE CHAIN-LENGTH RATES?")
say("=" * 112)
# Table 2 (K_eq in L/mol, Gamma_max mol/m2) and Table 3 / Fig. 3 rate constants (1/min), 250 W/L, 10 C, Ar
KEQ = {"PFOS": (1871, 5.0e-6), "PFHxS": (158, 5.7e-6), "PFBS": (40.4, 4.4e-6), "PFOA": (361, 4.4e-6), "PFHxA": (75.6, 4.8e-6), "PFBA": (31.7, 1.95e-6)}
KH = {c: k * 1e-3 * g for c, (k, g) in KEQ.items()}       # Henry length K = K_eq Gamma_max (m)
say("   Henry length K = K_eq x Gamma_max from Campbell Table 2: " + ", ".join(f"{c} {KH[c]*1e6:.3f} um" for c in KH))
RATE358 = {"PFOS": 0.028, "PFHxS": 0.030, "PFBS": 0.018, "PFOA": 0.048, "PFHxA": 0.053, "PFBA": 0.012}  # Table 3
FIG3 = {202: {"PFBS": 0.013, "PFBA": 0.007, "PFHxS": 0.012, "PFHxA": 0.019}, 358: {"PFBS": 0.018, "PFBA": 0.012, "PFHxS": 0.030, "PFHxA": 0.039},
        610: {"PFBS": 0.023, "PFBA": 0.017, "PFHxS": 0.022, "PFHxA": 0.036}, 1060: {"PFBS": 0.009, "PFBA": 0.008, "PFHxS": 0.012, "PFHxA": 0.022}}
load = lambda c, t: KH[c] * (1 - erfcx(np.sqrt(D[c] * t) / KH[c]))   # moles per area per unit C on a fresh flat wall after t
eq = lambda c: KH[c]                                                   # equilibrium (affinity-controlled) limit
FAM = {"sulfonates": ("PFBS", "PFHxS", "PFOS"), "carboxylates": ("PFBA", "PFHxA", "PFOA")}


def sse(lt, data, fams):
    t = 10 ** lt; s = 0.0
    for fam, (a, b, ref) in fams.items():
        for c in (a, b):
            if c in data and ref in data:
                s += (np.log(load(c, t) / load(ref, t)) - np.log(data[c] / data[ref])) ** 2
    return s


say("   358 kHz, rates relative to the C8 member of the same headgroup (headgroup chemistry cancels):")
say(f"   {'compound':8s}{'observed':>10s}{'equilibrium (K ratio)':>23s}{'delivery, fitted t':>20s}")
fit = minimize_scalar(lambda lt: sse(lt, RATE358, FAM), bounds=(-8, -1), method="bounded")
t358 = 10 ** fit.x
for fam, (a, b, ref) in FAM.items():
    for c in (a, b, ref):
        say(f"   {c:8s}{RATE358[c]/RATE358[ref]:10.2f}{eq(c)/eq(ref):23.3f}{load(c, t358)/load(ref, t358):20.2f}")
say(f"   fitted surface age t = {t358*1e6:.1f} us (diffusion length sqrt(Dt) for PFOA {np.sqrt(D['PFOA']*t358)*1e6:.3f} um); acoustic period at 358 kHz = {1/358e3*1e6:.2f} us")
say(f"   sum of squared log errors: delivery model {fit.fun:.3f};  equilibrium model "
    f"{sum((np.log(eq(c)/eq(FAM[f][2])) - np.log(RATE358[c]/RATE358[FAM[f][2]]))**2 for f in FAM for c in FAM[f][:2]):.3f}")
say("   PFHxA uses Table 3 (0.053); Fig. 3b of the same paper gives 0.039 for the same condition (inconsistency in the source).")
say("   Same test per frequency with the C6 compound as reference (C8 rates not reported at other frequencies):")
FAM6 = {"sulfonates": ("PFBS", "PFBS", "PFHxS"), "carboxylates": ("PFBA", "PFBA", "PFHxA")}
for f, data in FIG3.items():
    r = minimize_scalar(lambda lt: sse(lt, data, FAM6), bounds=(-9, -1), method="bounded")
    tt = 10 ** r.x
    say(f"   {f:5d} kHz: obs PFBS/PFHxS {data['PFBS']/data['PFHxS']:.2f}, PFBA/PFHxA {data['PFBA']/data['PFHxA']:.2f};  fitted t {tt*1e6:7.2f} us "
        f"-> model {load('PFBS',tt)/load('PFHxS',tt):.2f}, {load('PFBA',tt)/load('PFHxA',tt):.2f}; equilibrium {eq('PFBS')/eq('PFHxS'):.2f}, {eq('PFBA')/eq('PFHxA'):.2f};"
        f" period {1/f/1e3*1e6:.2f} us")

# ================================================================ C. thermal feasibility
say()
say("=" * 112)
say("C. CAN THE HEADGROUP COME OFF DURING ONE COLLAPSE?  k = A exp(-Ea/RT) (Krusic 2005), time to 99% loss = ln(100)/k")
say("=" * 112)
ARR = {"APFO, quartz (Krusic 2005)": (13.0, 150e3), "APFO, borosilicate (earlier, cited in Krusic 2005)": (13.6, 154e3),
       "PFOA acid, apparent, heterogeneous (Krusic 2005)": (12.2, 197e3)}
for nm, (lA, Ea) in ARR.items():
    cells = []
    for T in (1000, 1500, 1900, 2500):
        k = 10 ** lA * np.exp(-Ea / (8.314 * T))
        cells.append(f"{T} K: {np.log(100)/k:.1e} s")
    Tneed = [Ea / (8.314 * np.log(10 ** lA * tt / np.log(100))) for tt in (1e-7, 1e-6)]
    say(f"   {nm:52s} " + "; ".join(cells) + f";  T for 99% in 0.1 / 1 us: {Tneed[0]:.0f} / {Tneed[1]:.0f} K")
say("   Suslick 1986 (alkanes, 20 kHz): gas phase 5200 +- 650 K, thin liquid shell ~1900 K, reaction zone ~200 nm, < 2 us.")
say("   Pawar 2017 (venturi/orifice, air nucleus 10 um): T_max 5671-6000 K at first compression.")

# ================================================================ D. Kumar 2026
say()
say("=" * 112)
say("D. KUMAR ET AL. 2026 (orifice, 200 um, 48 bar, Cv 0.032, 22 C, pH 8.07, tap water, 0.5 L, 8.9 L/h): WHAT THE PER-PASS LOSS IMPLIES")
say("=" * 112)
k_pass = 2.38e-3                 # 1/pass, PFOS at 5 mg/L (Fig. 5b)
Q = 8.9e-3 / 3600                # m3/s
vo = 78.69
say(f"   reported k2 = {k_pass:.2e} per pass (5 mg/L PFOS): fraction of PFOS destroyed per litre passing the orifice = {1-np.exp(-k_pass):.2e}")
for r in RES:
    if r["name"] != "Kumar orifice":
        continue
    vcap_f = r["Nf"] / (Cmol * NA)          # m3 of solution cleared per cavity (fresh), linear in C so concentration cancels
    vcap_p = r["Np"] / (Cmol * NA)
    for lab, vc in (("fresh", vcap_f), ("pre-loaded", vcap_p)):
        nvp = k_pass / vc                    # cavities per m3 x p
        say(f"   R0 {r['R0']*1e6:4.0f} um, {lab:10s}: V_cap {vc*1e18:9.0f} um3 per cavity -> (cavities per mL passing) x p = {nvp*1e-6:9.2e};"
            f" with p = 1: {nvp*1e-6:9.2e} cavities/mL, {nvp*Q:9.2e} collapses/s")

open(os.path.join(HERE, "results_cavitation_model2.txt"), "w", encoding="utf-8").write("\n".join(OUT))

# ---------------------------------------------------------------- figure: one representative case
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r = next(x for x in RES if x["name"] == "Kumar orifice" and x["R0"] == 2e-6)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    for lab, s, ii, c in (("fresh", r["sol"], r["i"], "C0"), ("pre-loaded", r["solp"], r["ip"], "C1")):
        _, yy, vv = None, None, None
        ax[0].plot(s.t[:ii + 1] * 1e6, s.y[0][:ii + 1] * 1e6, color="k") if lab == "fresh" else None
        Rr = s.y[0][:ii + 1]; Cs = s.y[2][:ii + 1]
        ax[1].plot(s.t[:ii + 1] * 1e6, K0_PFOA * Rr ** 2 * Cs * 4 * np.pi * NA * Cmol, color=c, label=lab)
    ax[0].set_xlabel("time (us)"); ax[0].set_ylabel("bubble radius R (um)"); ax[0].set_title("Kumar orifice estimate, R0 2 um")
    ax[1].set_xlabel("time (us)"); ax[1].set_ylabel("PFOA on the wall (molecules, 1 ug/L)"); ax[1].legend(frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_cavitation_model2.png"), dpi=150)
except Exception as e:
    print("figure skipped:", e)
