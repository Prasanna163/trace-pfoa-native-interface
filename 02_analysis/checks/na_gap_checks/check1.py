"""Check 1: is the electrostatic (diffuse-layer) surface pressure already in the tension the model computes?
The model gets Pi by integrating the Gibbs equation over the TOTAL surface excesses (adsorbed PFOA + diffuse-layer
excess of PFOA and of the counter-ion, + native-bound species for the free acid).  If that is complete, it must equal the
equation-of-state sum  Pi_lattice(PFOA) + dPi_native + dPi_d,  with
  Pi_lattice = -Gm RT [ln(1-theta) + a theta^2],  Pi_native = Ns RT ln(1 + x_OH(1+x_Ca) + x_H)  (vacancy form),
  Pi_d = (RT/F) int_0^phi0 sigma_d dphi  (= (8 eps RT c)^0.5 (2RT/F)[cosh(phi0/2)-1] for 1:1; the reviewer's formula
  without the 2RT/F factor has units of charge, not tension).
"""
import sys, numpy as np
from nagap_lib import M
sys.stdout.reconfigure(encoding="utf-8")
R, T, F = M["R"], M["T"], M["F"]; g = M["g"]
BASES = {"registered": dict(Gm=4e-6, a_na=0.0, a_ca=None, Kh=0.0, prot="intrinsic"),
         "minimal": dict(Gm=2.47e-6, a_na=1.9, a_ca=None, Kh=15.0, prot="intrinsic")}
v = (*M["MEMBERS"]["E4 all labs"][:4], 0.0063)
lines = []
for bn, kw in BASES.items():
    for (na, ca, counter, pH, lab) in [(0.05, 0, "Na", 6.0, "Le A 50 mM NaCl"), (0.0, 0, "Na", 6.0, "Le A no salt"),
                                       (0.0, 0.01, "Ca", 6.0, "Le C 10 mM CaCl2")]:
        Cs = np.array([1e-6, 1e-5, 1e-4, 1e-3, 3e-3])
        PiG = M["curve"](v, na, ca, counter, pH, Cs, kw)
        def eos(C):
            st = M["state"](v, na, ca, C * 1000, counter, pH, **kw)
            th = st["G"] / kw["Gm"]; a = kw["a_na"]
            pl = -kw["Gm"] * R * T * (np.log1p(-th) + a * th * th)
            p = g["pmem"](v) if "pmem" in g else None
            p = M["pmem"](v)
            phi = st["phi"]; cCa = sum(c for n, z, c in st["sp"] if n == "Ca") / 1000
            xoh = p["Koh"] * 10 ** -(14 - st["pH"]) * np.exp(-phi); xh = p["Kh"] * 10 ** -st["pH"] * np.exp(phi)
            xca = p["Kca"] * cCa * np.exp(2 * phi) if cCa > 0 else 0.0
            pn = p["Ns"] * R * T * np.log(1 + xoh * (1 + xca) + xh)
            # Ca head binding / protonation: extra head states raise the lattice partition function; Langmuir form unchanged
            pdd = M["pi_d"](phi, st["sp"])
            return pl, pn, pdd, phi
        e0 = eos(1e-10)
        for C, pg in zip(Cs, PiG):
            pl, pn, pdd, phi = eos(C)
            tot = (pl - e0[0]) + (pn - e0[1]) + (pdd - e0[2])
            lines.append(f"{bn:10s} {lab:18s} C {C:7.1e} M  Gibbs {pg:6.2f}  EOS sum {tot*1e3:6.2f} = lattice {pl*1e3:6.2f} + native {(pn-e0[1])*1e3:6.3f} + diffuse {(pdd-e0[2])*1e3:6.2f}  (phi0 {phi:5.2f})")
txt = "\n".join(lines); print(txt); open("check1_output.txt", "w", encoding="utf-8").write(txt)
