"""Patched copy (in memory) of the v0.9 C-OH tension calculator for the five sodium-gap checks.  Original files unchanged.
Options in the module-level dict OPT (set per job):
  pKs   : surface pKa of the adsorbed head (intrinsic form, local H+ = bulk x e^{phi}); 2.2 registered (Musegades 2024)
  disp  : 1 -> native charge and native-bound species scaled by (1 - Gamma/Gamma_m) (PFOA displaces native sites)
  pid   : 1 -> add the Gouy-Chapman diffuse-layer pressure Pi_d = (RT/F) int_0^phi0 sigma_d dphi ON TOP of the Gibbs
           integral (a double count: see check1.py, the Gibbs integral already contains it); sensitivity only
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(os.path.dirname(HERE), "fix_combinations")
sys.path.insert(0, FIX)
import coh_q                       # noqa: E402  (gives the Q-patched source string coh_q.s)
s = coh_q.s
sig = 'pKs=2.2, Qc=0.0):'
assert sig in s
s = s.replace(sig, 'pKs=2.2, Qc=0.0):\n    pKs = OPT.get("pKs", pKs); disp = OPT.get("disp", 0)', 1)
old = '        return sd - (g["native"](phi, pH, p, cCa) + F * G'
assert s.count(old) == 1
s = s.replace(old, '        return sd - (g["native"](phi, pH, p, cCa) * (1 - disp * G / Gm) + F * G')
old = '    return dict(phi=phi, G=G, fC=fC, fH=fH, fN=fN, D=D, nOH=nOH, nH=nH, nCa=nCa, sp=sp, pH=pH)'
assert s.count(old) == 1
s = s.replace(old, '''    nOH, nH, nCa = (x * (1 - disp * G / Gm) for x in (nOH, nH, nCa))
    sg = np.sqrt(max(2 * EPS * R * T * sum(c * np.expm1(z * phi) for n, z, c in sp), 0))
    return dict(phi=phi, G=G, fC=fC, fH=fH, fN=fN, D=D, nOH=nOH, nH=nH, nCa=nCa, sp=sp, pH=pH,
                native=g["native"](phi, pH, p, cCa) * (1 - disp * G / Gm))''')
old = '''        vals.append(gibbs_integrand(st, C, counter))
    vals = np.array(vals)'''
assert s.count(old) == 1
s = s.replace(old, '''        vals.append(gibbs_integrand(st, C, counter))
        phis.append(st["phi"]); sps.append(st["sp"])
    vals = np.array(vals)''')
s = s.replace('''    vals = []
    for lc in lgrid:''', '''    vals = []; phis = []; sps = []
    for lc in lgrid:''', 1)
old = '''    return np.interp(np.log10(Cmol), lgrid, Pi)'''
assert s.count(old) == 1
s = s.replace(old, '''    if OPT.get("pid"):
        Pi = Pi + 1e3 * np.array([pi_d(f, sp) for f, sp in zip(phis, sps)]) - 1e3 * pi_d(phis[0], sps[0])
    return np.interp(np.log10(Cmol), lgrid, Pi)


def sig_d(phi, sp):
    return np.sign(phi) * np.sqrt(max(2 * EPS * R * T * sum(c * np.expm1(z * phi) for n, z, c in sp), 0.0))


def pi_d(phi, sp, n=200):
    """Gouy-Chapman diffuse-layer pressure, N/m: (RT/F) int_0^phi sigma_d dphi' (equals (8RTc/kappa)(cosh(phi/2)-1) for 1:1)"""
    x = np.linspace(0, phi, n)
    return R * T / F * np.trapezoid([sig_d(t, sp) for t in x], x)''')
M = {"__file__": coh_q.SRC, "__name__": "lib", "OPT": {}}
exec(compile(s, coh_q.SRC, "exec"), M)
