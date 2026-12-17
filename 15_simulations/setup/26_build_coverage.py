"""Coverage series: n PFOA anions on EACH surface of the water slab, one Na+ per PFOA, optional NaCl.

Usage: python 26_build_coverage.py <job name> <n per surface, a square number or 0> <NaCl molarity> [ca]
        "ca": Ca2+ counter-ions (one per two PFOA, AMBER99SB-ILDN Ca2+) instead of Na+; NaCl molarity must be 0
Input:  bench/nvt.gro (equilibrated 5 x 5 x 16 nm slab, waters only are used), runs/M2_trag (PFOA coords + Trag-Zahn itp)
Output: runs/<job>/start.gro, topol.top, itps
"""
import os
import shutil
import sys
import numpy as np
from scipy.spatial import cKDTree

name, n, molar = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
CA = len(sys.argv) > 4 and sys.argv[4] == "ca"
assert not (CA and molar > 0), "Ca2+ counter-ions only, no added salt"
rng = np.random.default_rng(1000 * n + int(10 * molar))
HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.join(HERE, "..")
OUT = os.path.join(SIM, "runs", name)
os.makedirs(OUT, exist_ok=True)
Z_LO, Z_HI, DEPTH = 5.52, 10.46, 0.30          # Gibbs surfaces and head depth from M2_surface


def read_gro(path):
    L = open(path).read().splitlines()
    body = L[2:2 + int(L[1])]
    atoms = [(l[5:10].strip(), l[10:15].strip(), np.array([float(l[20:28]), float(l[28:36]), float(l[36:44])])) for l in body]
    return atoms, np.array([float(v) for v in L[-1].split()[:3]])


slab, box = read_gro(os.path.join(SIM, "bench", "nvt.gro"))
W = np.array([a[2] for a in slab if a[0] == "SOL"]).reshape(-1, 4, 3)
assert 4000 < len(W) < 4200, len(W)
assert Z_LO - 0.8 < np.percentile(W[:, 0, 2], 1) < Z_LO + 0.8 and Z_HI - 0.8 < np.percentile(W[:, 0, 2], 99) < Z_HI + 0.8

tmpl, _ = read_gro(os.path.join(SIM, "runs", "M2_trag", "start.gro"))
tmpl = [a for a in tmpl if a[0] == "PFO"]
names = [a[1] for a in tmpl]
X = np.array([a[2] for a in tmpl])
assert len(tmpl) == 25
head = [i for i, a in enumerate(names) if a in ("C", "O", "O1")]
tail = [i for i, a in enumerate(names) if a in ("C1", "C2", "C3", "C4", "C5", "C6", "C7")]
X = X - X[head].mean(0)
u = X[tail].mean(0)
u /= np.linalg.norm(u)


def rot(axis, angle):
    a = axis / np.linalg.norm(axis)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


def align(a, b):
    v = np.cross(a, b)
    if np.linalg.norm(v) < 1e-8:
        return np.eye(3) if a @ b > 0 else rot(np.array([1.0, 0, 0]), np.pi)
    return rot(v, np.arccos(np.clip(a @ b, -1, 1)))


placed = np.empty((0, 3))
mols = []
k = int(round(np.sqrt(n)))
assert k * k == n, "n must be a square number"
for side, z, up in ((1, Z_HI - DEPTH, 1.0), (0, Z_LO + DEPTH, -1.0)):
    for i in range(k):
        for j in range(k):
            for attempt in range(2000):
                tilt_max = np.radians(max(5.0, (60 if n <= 16 else 30) * (1 - attempt / 2000)))
                pos = np.array([(i + 0.5) * box[0] / k, (j + 0.5) * box[1] / k, z])
                pos[:2] += rng.uniform(-0.08, 0.08, 2)
                phi = rng.uniform(0, 2 * np.pi)
                R = rot(np.array([np.cos(phi), np.sin(phi), 0]), rng.uniform(0, tilt_max)) \
                    @ rot(np.array([0, 0, up]), rng.uniform(0, 2 * np.pi)) @ align(u, np.array([0, 0, up]))
                Y = X @ R.T + pos
                if len(placed) == 0 or cKDTree(placed % box, boxsize=box).query(Y % box)[0].min() > 0.18:
                    break
            else:
                raise SystemExit(f"could not place molecule {i},{j} on side {side}")
            assert np.dot(Y[tail].mean(0) - Y[head].mean(0), [0, 0, up]) > 0
            placed = np.vstack([placed, Y])
            mols.append(Y)

if len(mols):
    tree = cKDTree(placed % box, boxsize=box)
    dmin = tree.query((W[:, :3].reshape(-1, 3)) % box)[0].reshape(-1, 3).min(1)
    W = W[dmin > 0.25]
npair = int(round(molar * len(W) / 55.5))
n_na, n_cl = (n if CA else 2 * n + npair), npair     # with CA, n_na counts Ca2+ (2n PFOA charges / 2)

# ions replace random waters well inside the slab, at least 0.5 nm apart and clear of PFOA
inside = np.where((W[:, 0, 2] > Z_LO + 0.5) & (W[:, 0, 2] < Z_HI - 0.5))[0]
rng.shuffle(inside)
chosen = []
for m in inside:
    if len(chosen) == n_na + n_cl:
        break
    p = W[m, 0]
    d = [np.linalg.norm((p - W[c, 0]) - box * np.round((p - W[c, 0]) / box)) for c in chosen]
    if (not d or min(d) > 0.5) and (not len(mols) or tree.query(p % box)[0] > 0.4):
        chosen.append(m)
assert len(chosen) == n_na + n_cl, (len(chosen), n_na + n_cl)
ions = [W[m, 0] for m in chosen]
W = np.delete(W, chosen, axis=0)

gro = []
res = 0


def add(resname, atom, x):
    gro.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (res % 100000, resname, atom, (len(gro) + 1) % 100000, *x))


for Y in mols:
    res += 1
    for a, x in zip(names, Y):
        add("PFO", a, x)
for t, p in enumerate(ions):
    res += 1
    cat = "CA" if CA else "NA"
    add(cat if t < n_na else "CL", cat if t < n_na else "CL", p)
for mol in W:
    res += 1
    for a, x in zip(("OW", "HW1", "HW2", "MW"), mol):
        add("SOL", a, x)
assert len(gro) == 25 * 2 * n + n_na + n_cl + 4 * len(W)
assert -2 * n + (2 if CA else 1) * n_na - n_cl == 0
open(os.path.join(OUT, "start.gro"), "w", newline="\n").write(
    "\n".join([f"{name}: {n} PFOA per surface, {npair} NaCl pairs", str(len(gro)), *gro, "%10.5f%10.5f%10.5f" % tuple(box)]) + "\n")

top = open(os.path.join(SIM, "runs", "M2_trag", "topol.top")).read().split("[ system ]")[0]
rows = [("pfoa", 2 * n), ("CA" if CA else "NA", n_na), ("CL", n_cl), ("SOL", len(W))]
if CA:
    top = top.replace('#include "na.itp"', '#include "na.itp"\n#include "ca.itp"')
    assert '#include "ca.itp"' in top
top += f"[ system ]\n{name}\n[ molecules ]\n" + "".join(f"{m}  {c}\n" for m, c in rows if c)
open(os.path.join(OUT, "topol.top"), "w", newline="\n").write(top)
for f in ("ff_types.itp", "pfoa.itp", "tip4p2005.itp", "na.itp", "cl.itp"):
    shutil.copy(os.path.join(SIM, "runs", "M2_trag", f), os.path.join(OUT, f))
if CA:   # AMBER99SB-ILDN Ca2+ (type C0 in the GROMACS distribution): sigma 0.305240 nm, epsilon 1.92376 kJ/mol
    open(os.path.join(OUT, "ff_types.itp"), "a", newline="\n").write("Ca_ff  20  40.080  0.0  A  0.305240  1.92376\n")
    open(os.path.join(OUT, "ca.itp"), "w", newline="\n").write("[ moleculetype ]\nCA  1\n[ atoms ]\n1  Ca_ff  1  CA  CA  1  2.0  40.080\n")
print(f"{name}: PFOA {2 * n} ({n} per surface, {box[0] * box[1] / n if n else float('inf'):.2f} nm2 each), "
      f"Na {n_na}, Cl {n_cl}, water {len(W)}, atoms {len(gro)}")
