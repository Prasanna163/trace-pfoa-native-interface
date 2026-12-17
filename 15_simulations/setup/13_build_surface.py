"""Build the M2 start with PFOA at the air-water interface: head in the water just below the top surface,
tail pointing up into the vacuum. Na+ placed in the water beside it. Water molecules that overlap are removed.

Input:  bench/nvt.gro (equilibrated slab, 5 x 5 x 16 nm box)
Output: runs/M2_surface/start.gro and topol.top (water count updated)
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "..", "bench")
OUT = os.path.join(HERE, "..", "runs", "M2_surface")
os.makedirs(OUT, exist_ok=True)

lines = open(os.path.join(BENCH, "nvt.gro")).read().splitlines()
title, n_atoms, body, box = lines[0], int(lines[1]), lines[2:2 + int(lines[1])], lines[-1]
box = np.array([float(v) for v in box.split()[:3]])

pfo, na, water = [], [], []
for line in body:
    # fixed gro columns; nvt.gro also carries velocities after col 44, so never take the last 3 tokens
    res, name = line[5:10].strip(), line[10:15].strip()
    xyz = np.array([float(line[20:28]), float(line[28:36]), float(line[36:44])])
    if res == "PFO":
        pfo.append((name, xyz, line))
    elif res == "NA":
        na.append((xyz, line))
    else:
        water.append((xyz, line))
assert len(pfo) == 25 and len(na) == 1 and len(water) % 4 == 0, (len(pfo), len(na), len(water))
print(f"PFOA atoms {len(pfo)}, Na+ {len(na)}, water molecules {len(water)//4}")

# PFOA geometry: head = carboxylate C, O, O1; tail = C1..C7
names = [p[0] for p in pfo]; X = np.array([p[1] for p in pfo])
head_idx = [i for i, n in enumerate(names) if n in ("C", "O", "O1")]
tail_idx = [i for i, n in enumerate(names) if n in ("C1", "C2", "C3", "C4", "C5", "C6", "C7")]
head_com, tail_com = X[head_idx].mean(0), X[tail_idx].mean(0)
u = tail_com - head_com; u /= np.linalg.norm(u)
target = np.array([box[0] / 2, box[1] / 2, 10.5 - 0.4 + 0.0])  # head COM 0.4 nm below the top surface (z = 10.5)
# rotation taking u onto +z (Rodrigues)
z = np.array([0, 0, 1.0]); v = np.cross(u, z); c = np.dot(u, z); s = np.linalg.norm(v)
if s < 1e-8:
    R = np.eye(3) if c > 0 else np.diag([1, -1, -1.0])
else:
    k = v / s; K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    R = np.eye(3) + s * K + (1 - c) * K @ K
Xnew = (X - head_com) @ R.T + target
print(f"head COM at z = {Xnew[head_idx,2].mean():.2f} nm, tail COM at z = {Xnew[tail_idx,2].mean():.2f} nm (air side)")

# Na+ beside the head, in water 0.6 nm from the head in x
na_pos = target + np.array([0.6, 0.0, -0.6])

def pbc(d):
    return d - box * np.round(d / box)

# remove water molecules with any atom within 0.25 nm of PFOA or Na+
keep = []
probes = np.vstack([Xnew, na_pos[None, :]])
for m in range(len(water) // 4):
    atoms = np.array([water[4 * m + k][0] for k in range(4)])
    d = np.min([np.linalg.norm(pbc(atoms - p), axis=1).min() for p in probes])
    if d > 0.25:
        keep.append(m)
removed = len(water) // 4 - len(keep)
print(f"removed {removed} overlapping waters, kept {len(keep)}")

# write gro: PFOA, Na+, then kept waters (4 sites each, as in the original file)
out = [title.replace("PFOA", "PFOA surface start"), "%d" % (25 + 1 + 4 * len(keep))]
serial = 1
for i, (name, _, line) in enumerate(pfo):
    x = Xnew[i]
    out.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (1, "PFO", name, serial, x[0], x[1], x[2])); serial += 1
out.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (2, "NA", "NA", serial, na_pos[0], na_pos[1], na_pos[2])); serial += 1
res = 3
for m in keep:
    for k in range(4):
        xyz, line = water[4 * m + k]
        atom = line.split()[1] if len(line.split()) == 6 else line.split()[1][:2]
        name = ["OW", "HW1", "HW2", "MW"][k]
        out.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (res, "SOL", name, serial, xyz[0], xyz[1], xyz[2])); serial += 1
    res += 1
out.append("%10.5f%10.5f%10.5f" % tuple(box))
open(os.path.join(OUT, "start.gro"), "w").write("\n".join(out) + "\n")

topo = open(os.path.join(BENCH, "topol.top")).read().splitlines()
topo = [("SOL   %d" % len(keep)) if l.startswith("SOL ") else l for l in topo]
open(os.path.join(OUT, "topol.top"), "w").write("\n".join(topo) + "\n")
for f in ("ff_types.itp", "pfoa.itp", "tip4p2005.itp", "na.itp"):
    open(os.path.join(OUT, f), "w").write(open(os.path.join(BENCH, f)).read())
print("wrote runs/M2_surface/start.gro and topol.top")
