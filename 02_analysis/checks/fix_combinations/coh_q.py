"""C-OH solver of ../calcium_datasets/test_calcium_datasets.py with one optional extra term, loaded by patching its
source in memory (the original file is not changed):
  Q  : MD charge correction (v0.6-v0.9 SI 'Charge correction'): a fraction f = Xi/(Xi + c) of the free PFOA heads is
       neutralised by Na+ at the head plane, c = 11.0 fitted there to the three MD contact fractions (C04, C16, C36; MD only).
       Xi = 2 pi lB^2 sigma (z = 1), lB = 0.714 nm, sigma = PFOA charge density (nm^-2) = Gamma x 6.022e5.
Usage: from coh_q import Mq; Mq['state'](..., Qc=11.0)"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "calcium_datasets", "test_calcium_datasets.py")
s = open(SRC, encoding="utf-8").read().rsplit("if __name__ == \"__main__\":", 1)[0]
old_sig = 'def state(v, na, ca, C, counter, pH, Gm, a_na, a_ca, Kh, KNa=0.0, prot="apparent", pKs=2.2):'
assert old_sig in s
s = s.replace(old_sig, old_sig.replace('pKs=2.2):', 'pKs=2.2, Qc=0.0):'))
old_bal = '        return sd - (g["native"](phi, pH, p, cCa) + F * G * (1 - 2 * fC - fH))'
assert old_bal in s
s = s.replace(old_bal, '''        fq = (lambda xi: xi / (xi + Qc))(2 * 3.14159265 * 0.714 ** 2 * G * 6.022e5) if Qc > 0 else 0.0
        return sd - (g["native"](phi, pH, p, cCa) + F * G * ((1 - fC - fH) * (1 - fq) - fC))''')
old_end = '    fH = fH - fN\n'
assert old_end in s
s = s.replace(old_end, '''    fH = fH - fN
    if Qc > 0:
        _fq = (lambda xi: xi / (xi + Qc))(2 * 3.14159265 * 0.714 ** 2 * G * 6.022e5)
        fN = fN + (1 - fC - fH - fN) * _fq
''', 1)
Mq = {"__file__": SRC, "__name__": "lib"}
exec(compile(s, SRC, "exec"), Mq)
