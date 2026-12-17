"""Neutral PFOA (perfluorooctanoic acid, COOH) mol2 from the anion geometry in bench/pfoa.mol2.
Adds H on atom 1 (O), syn to the carbonyl; atom 3 becomes the C=O oxygen. AM1-BCC charges are made afterwards
by acpype/antechamber (net charge 0), which re-optimises the geometry with AM1.
Usage: python 46_neutral_mol2.py  -> neutral/pfoah.mol2"""
import os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(H, "..")
L = open(os.path.join(S, "bench", "pfoa.mol2")).read().splitlines()
a0 = L.index("@<TRIPOS>ATOM"); b0 = L.index("@<TRIPOS>BOND")
atoms = [l.split() for l in L[a0 + 1:a0 + 26]]
X = np.array([[float(a[2]), float(a[3]), float(a[4])] for a in atoms])
O1, C, O3 = X[0], X[1], X[2]
v = (O1 - C) / np.linalg.norm(O1 - C)
w = (O3 - C) - np.dot(O3 - C, v) * v; w /= np.linalg.norm(w)
Hpos = O1 + 0.97 * (np.cos(np.radians(72)) * v + np.sin(np.radians(72)) * w)
types = {1: "O.3", 2: "C.2", 3: "O.2"}
rows = []
for i, a in enumerate(atoms, 1):
    rows.append("%7d %-4s %10.4f %10.4f %10.4f %-6s 1  PFH  0.0000" % (i, a[1], *X[i - 1], types.get(i, a[5])))
rows.append("%7d %-4s %10.4f %10.4f %10.4f %-6s 1  PFH  0.0000" % (26, "H", *Hpos, "H"))
bonds = []
for l in L[b0 + 1:]:
    f = l.split()
    if len(f) < 4 or not f[0].isdigit():
        break
    i, j, t = int(f[1]), int(f[2]), f[3]
    if {i, j} == {1, 2}: t = "1"
    if {i, j} == {2, 3}: t = "2"
    bonds.append((i, j, t))
bonds.append((1, 26, "1"))
out = ["@<TRIPOS>MOLECULE", "PFH", f" 26 {len(bonds)} 1 0 0", "SMALL", "USER_CHARGES", "", "@<TRIPOS>ATOM", *rows, "@<TRIPOS>BOND"]
out += ["%6d %5d %5d %s" % (k, i, j, t) for k, (i, j, t) in enumerate(bonds, 1)]
os.makedirs(os.path.join(S, "neutral"), exist_ok=True)
open(os.path.join(S, "neutral", "pfoah.mol2"), "w", newline="\n").write("\n".join(out) + "\n")
print("wrote neutral/pfoah.mol2, O-H", np.linalg.norm(Hpos - O1).round(3), "nm-ish(A)")
