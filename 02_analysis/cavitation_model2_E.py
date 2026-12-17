"""
Section E of Model 2 (2026-11-17): what affinity, salt, pH and chain length can still do in the orifice.
Reuses the solver and inputs of cavitation_model2.py (its code up to section A, exec'd here) without rerunning A-D.

E1  Salt and pH act only through the pre-loaded nucleus. Given R(t), the transport problem is linear in C and in the
    initial wall load, so N(K_i) = N_fresh + (N_pre,ref - N_fresh) * K_i / K_i,ref exactly (superposition); K_i from model_calculator (E4).
E2  Kumar 2026: PFHxS lost 14% vs PFOS 25% under the same treatment. Same sulfonate headgroup, so the destruction step p cancels and
    the k ratio tests delivery. Observed ratio ln(0.86)/ln(0.75). Two Henry lengths: Campbell 2009 (surface tension, mM range) and
    Campbell x 40 (our trace K0 for PFOA is ~40x Campbell's PFOA value), fresh wall, Kumar recipe.
Run: python cavitation_model2_E.py -> results_cavitation_model2_E.txt
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "cavitation_model2.py"), encoding="utf-8").read()
ns = {"__file__": os.path.join(HERE, "cavitation_model2.py"), "__name__": "m2"}
exec(src.split("# ================================================================ A. checks")[0], ns)
mc = {"__file__": os.path.join(HERE, "model_calculator.py"), "__name__": "mc"}
exec(open(mc["__file__"], encoding="utf-8").read().split('if __name__ == "__main__":')[0], mc)
run, inventory, first_violent, D, K0, KREF, NA, rho = (ns[k] for k in ("run", "inventory", "first_violent", "D", "K0_PFOA", "KI_PFOA", "NA", "rho"))
KREF = KREF["10 mM"]
OUT = []


def say(s=""):
    print(s, flush=True); OUT.append(s)


# Kumar orifice recipe, identical to cavitation_model2.py section A
Qk = 8.9e-3 / 3600; upk = Qk / (np.pi * 0.002 ** 2); Lrec = 8 * 4e-3
tauK = 2 * Lrec / (78.69 + upk)
PM = (48e5 - 1.013e5) * Qk / (rho * Lrec * np.pi * 0.002 ** 2)
lK = 0.08 * (200e-6 + 4e-3) / 2
utK = (PM * lK) ** (1 / 3); fTK = utK / lK
KUM = dict(P2=1.016e5, tau=tauK, dPT=(78.69, upk, utK), fT=fTK)


def wall_load(R0, Dm, K, G0):
    """PFAS on the wall at the first collapse, in units of C_inf x m3 (multiply by C NA for molecules); None if no collapse"""
    sol, y, vol = run(R0, KUM["P2"], KUM["tau"], Dm, K, G0, Cinf=1.0, dPT=KUM["dPT"], fT=KUM["fT"], tmax=1.5 * KUM["tau"])
    i = first_violent(sol)
    return None if i is None else inventory(sol, y, vol, K)[0][i] * 4 * np.pi, sol.t[i] if i is not None else None


Cmol = 1e-3 / ns["MW"]["PFOA"]              # PFOA, mol/m3 at 1 ug/L
say("=" * 112)
say("E1. SALT AND pH ACT ONLY THROUGH THE PRE-LOADED NUCLEUS (Kumar orifice, PFOA 1 ug/L, wall K0 during the event)")
say("=" * 112)
v = mc["MEMBERS"]["E4 all labs"]
base = {}
for R0 in (2e-6, 10e-6, 20e-6):
    nf, _ = wall_load(R0, D["PFOA"], K0, 0.0)
    npre, _ = wall_load(R0, D["PFOA"], K0, KREF)
    base[R0] = (nf, npre)
say("   N at collapse (molecules) = N_fresh + (N_pre,10mM - N_fresh) K_i/K_i(10 mM);  % = change from a nucleus-free (fresh) wall")
for pH in (5.0, 7.0, 8.07, 9.0):
    for nacl in (0.1, 1.0, 10.0, 100.0):
        Ki = mc["predict"](v, nacl, pH)["K_cm"] / 100
        cells = []
        for R0, (nf, npre) in base.items():
            N = (nf + (npre - nf) * Ki / KREF) * Cmol * NA
            cells.append(f"R0 {R0*1e6:2.0f} um: {N:8.0f} ({(N/(nf*Cmol*NA)-1)*100:+5.1f}%)")
        say(f"   pH {pH:5.2f}, NaCl {nacl:6.1f} mM, K_i {Ki*1e6:6.1f} um:  " + ";  ".join(cells))
say("   Equilibrium K_i spans ~15x over this grid; the collapse inventory moves by at most the % shown: salt and pH reach the orifice")
say("   only through nuclei of ~10 um and larger, which Morch 2007 puts at the upper end of skin-stabilised nuclei (0.7-13.5 um diameter).")

say()
say("=" * 112)
say("E2. KUMAR 2026: PFHxS vs PFOS UNDER THE SAME TREATMENT (fresh wall, Kumar orifice; sulfonate headgroup in both, so p cancels)")
say("=" * 112)
obs = np.log(1 - 0.14) / np.log(1 - 0.25)
KC = {"PFOS": 9.355e-6, "PFHxS": 0.901e-6}  # m, Campbell 2009 Table 2 (K_eq x Gamma_max), cavitation_model2.py section B
say(f"   observed k(PFHxS)/k(PFOS) = ln(0.86)/ln(0.75) = {obs:.3f}  (end-point removals read from Kumar 2026; same run conditions)")
say(f"   D (Schaefer 2019): PFOS {D['PFOS']:.2e}, PFHxS {D['PFHxS']:.2e} m2/s (PFHxS +-0.1e-9, flagged in the source as low for its size)")
for lab, f in (("Campbell K", 1.0), ("Campbell K x 40", 40.0)):
    res = {}
    for c in ("PFOS", "PFHxS"):
        res[c] = {R0: wall_load(R0, D[c], KC[c] * f, 0.0) for R0 in (2e-6, 10e-6)}
    for R0 in (2e-6, 10e-6):
        (nO, t), (nH, _) = res["PFOS"][R0], res["PFHxS"][R0]
        eqr = KC["PFHxS"] / KC["PFOS"]
        say(f"   {lab:16s} K PFOS {KC['PFOS']*f*1e6:6.1f} um, PFHxS {KC['PFHxS']*f*1e6:6.2f} um, R0 {R0*1e6:2.0f} um, t_col {t*1e6:5.1f} us:"
            f"  delivery model {nH/nO:.3f}; equilibrium (K ratio) {eqr:.3f}; pure early-time sqrt(D ratio) {np.sqrt(D['PFHxS']/D['PFOS']):.3f}")
say("   The delivery model sits between equilibrium and the pure sqrt(D) limit; which value it takes depends on how much the PFHxS wall")
say("   saturates within ~100 us (Da = 2 sqrt(Dt/pi)/K).")

open(os.path.join(HERE, "results_cavitation_model2_E.txt"), "w", encoding="utf-8").write("\n".join(OUT))
