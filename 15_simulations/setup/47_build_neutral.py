"""Neutral-monolayer series for the equation of state: n protonated PFOA (COOH, net charge 0) on EACH face of the
same 5 x 5 x 16 nm water slab as the C-series, no ions at all. Same force field as C04-C36 (GAFF2, AM1-BCC for the
neutral molecule, Trag & Zahn chain torsions, TIP4P/2005). With no charges in the monolayer there is no electrostatic
double-layer pressure, so the MD surface pressure is the non-electrostatic (chain + head) part directly.
Usage: python 47_build_neutral.py <job> <n per face, square> ; writes runs/<job>/start.gro, topol.top, itps"""
import os, shutil, sys
import numpy as np
from scipy.spatial import cKDTree
name, n = sys.argv[1], int(sys.argv[2])
rng = np.random.default_rng(7000 + n)
H = os.path.dirname(os.path.abspath(__file__)); SIM = os.path.join(H, ".."); NEU = os.path.join(SIM, "neutral")
OUT = os.path.join(SIM, "runs", name); os.makedirs(OUT, exist_ok=True)
Z_LO, Z_HI, DEPTH = 5.52, 10.46, 0.30


def read_gro(path):
    L = open(path).read().splitlines(); body = L[2:2 + int(L[1])]
    return [(l[5:10].strip(), l[10:15].strip(), np.array([float(l[20:28]), float(l[28:36]), float(l[36:44])])) for l in body], \
        np.array([float(v) for v in L[-1].split()[:3]])


slab, box = read_gro(os.path.join(SIM, "bench", "nvt.gro"))
W = np.array([a[2] for a in slab if a[0] == "SOL"]).reshape(-1, 4, 3)
tmpl, _ = read_gro(os.path.join(NEU, "pfoah.acpype", "pfoah_GMX.gro"))
names = [a[1] for a in tmpl]; X = np.array([a[2] for a in tmpl]); assert len(tmpl) == 26
head = [i for i, a in enumerate(names) if a in ("C", "O", "O1", "H")]
tail = [i for i, a in enumerate(names) if a in ("C1", "C2", "C3", "C4", "C5", "C6", "C7")]
X = X - X[head].mean(0); u = X[tail].mean(0); u /= np.linalg.norm(u)


def rot(axis, ang):
    a = axis / np.linalg.norm(axis); K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def align(a, b):
    v = np.cross(a, b)
    return rot(v, np.arccos(np.clip(a @ b, -1, 1))) if np.linalg.norm(v) > 1e-8 else np.eye(3)


placed = np.empty((0, 3)); mols = []; k = int(round(np.sqrt(n))); assert k * k == n
for side, z, up in ((1, Z_HI - DEPTH, 1.0), (0, Z_LO + DEPTH, -1.0)):
    for i in range(k):
        for j in range(k):
            for att in range(4000):
                tmax = np.radians(max(2.0, (60 if n <= 16 else 30) * (1 - att / 4000)))
                pos = np.array([(i + 0.5 + 0.5 * (j % 2) * (k > 5)) * box[0] / k, (j + 0.5) * box[1] / k, z]); pos[:2] += rng.uniform(-0.05, 0.05, 2)
                ph = rng.uniform(0, 2 * np.pi)
                R = rot(np.array([np.cos(ph), np.sin(ph), 0]), rng.uniform(0, tmax)) @ rot(np.array([0, 0, up]), rng.uniform(0, 2 * np.pi)) @ align(u, np.array([0, 0, up]))
                Y = X @ R.T + pos
                if len(placed) == 0 or cKDTree(placed % box, boxsize=box).query(Y % box)[0].min() > 0.17:
                    break
            else:
                raise SystemExit(f"could not place {i},{j} side {side}")
            placed = np.vstack([placed, Y]); mols.append(Y)
tree = cKDTree(placed % box, boxsize=box)
dmin = tree.query(W.reshape(-1, 3) % box)[0].reshape(-1, 4).min(1)
W = W[dmin > 0.25]
gro = []


def add(res, rn, at, x):
    gro.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (res % 100000, rn, at, (len(gro) + 1) % 100000, *x))


r = 0
for Y in mols:
    r += 1
    for a, x in zip(names, Y): add(r, "PFH", a, x)
for m in W:
    r += 1
    for a, x in zip(("OW", "HW1", "HW2", "MW"), m): add(r, "SOL", a, x)
open(os.path.join(OUT, "start.gro"), "w", newline="\n").write("\n".join([f"{name}: {n} neutral PFOA per face", str(len(gro)), *gro, "%10.5f%10.5f%10.5f" % tuple(box)]) + "\n")
top = ('[ defaults ]\n1        2         yes       0.5     0.8333\n#include "ff_types.itp"\n#include "pfoah.itp"\n#include "tip4p2005.itp"\n'
       f"[ system ]\n{name}\n[ molecules ]\npfoah  {2 * n}\nSOL  {len(W)}\n")
open(os.path.join(OUT, "topol.top"), "w", newline="\n").write(top)
for f in ("ff_types.itp", "pfoah.itp"): shutil.copy(os.path.join(NEU, f), OUT)
shutil.copy(os.path.join(SIM, "runs", "M2_trag", "tip4p2005.itp"), OUT)
print(f"{name}: {2*n} PFOA-H ({box[0]*box[1]/n:.3f} nm2 each, Gamma {n/(box[0]*box[1])/0.6022:.2f} umol/m2), water {len(W)}")
