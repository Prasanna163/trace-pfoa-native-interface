"""Lateral structure of neutral (PFH) and anionic (PFO) PFOA monolayers.

For each frame and each face of the slab: cluster the molecules by the lateral distance between
their head carbons (single linkage, cutoff RC, periodic in x and y), and measure the fraction of the
face area covered by PFOA (xy cells of side CELL that hold any PFOA atom). A raft shows up as one
large cluster that covers a small part of the face; a dispersed monolayer as many small clusters
spread over most of it. Also splits the surface-tension series in two halves to show drift.

Usage: python raft_analysis.py   (writes raft_summary.txt/json here)
Needs <run>_frames.gro in this folder, made from the trajectories (not in this repository) with
  echo System | gmx trjconv -f prod.xtc -s prod.tpr -b 2000 -dt 500 -o <run>_frames.gro
for N09, N16, N25, N36, N49 and C36; the tension halves read 15_simulations/runs/<run>/surften.xvg.
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "..", "..", "..", "15_simulations", "runs")
RC, CELL = 0.65, 0.30  # nm


def frames(path, keep_res, every=1, t_min=0.0):
    """Yield (t, xyz of solute atoms, atom names, resid, box) from a multi-frame gro."""
    with open(path) as f:
        k = 0
        while True:
            title = f.readline()
            if not title:
                return
            n = int(f.readline())
            t = float(title.split("t=")[1].split()[0]) if "t=" in title else 0.0
            use = (k % every == 0) and t >= t_min
            xyz, names, rid = [], [], []
            for _ in range(n):
                line = f.readline()
                if use and line[5:10].strip() in keep_res:
                    rid.append(int(line[0:5]))
                    names.append(line[10:15].strip())
                    xyz.append((float(line[20:28]), float(line[28:36]), float(line[36:44])))
            box = [float(v) for v in f.readline().split()[:3]]
            k += 1
            if use:
                yield t, np.array(xyz), names, np.array(rid), np.array(box)


def clusters(p, L):
    n = len(p)
    d = p[:, None, :] - p[None, :, :]
    d -= L * np.round(d / L)
    adj = (np.hypot(d[..., 0], d[..., 1]) < RC)
    seen, sizes = np.zeros(n, bool), []
    for i in range(n):
        if seen[i]:
            continue
        stack, s = [i], 0
        seen[i] = True
        while stack:
            j = stack.pop(); s += 1
            for m in np.nonzero(adj[j] & ~seen)[0]:
                seen[m] = True; stack.append(m)
        sizes.append(s)
    return sorted(sizes, reverse=True)


def analyse(path, res, every, t_min):
    out = []
    for t, xyz, names, rid, box in frames(path, {res}, every, t_min):
        names = np.array(names)
        zc = xyz[:, 2].mean()
        heads = xyz[names == "C"]
        hrid = rid[names == "C"]
        L = box[:2]
        for face in (heads[:, 2] > zc, heads[:, 2] <= zc):
            hp = heads[face][:, :2] % L
            sizes = clusters(hp, L)
            mol = set(hrid[face])
            a = xyz[np.isin(rid, list(mol))][:, :2] % L
            nx, ny = (L / CELL).astype(int)
            grid = np.zeros((nx, ny), bool)
            grid[(a[:, 0] / L[0] * nx).astype(int) % nx, (a[:, 1] / L[1] * ny).astype(int) % ny] = True
            out.append(dict(t=t, n=len(hp), largest=sizes[0] / len(hp), nclust=len(sizes), cover=grid.mean()))
    return out


def tension_halves(run):
    d = np.loadtxt(os.path.join(RUNS, run, "surften.xvg"), comments=("#", "@"))
    t, g = d[:, 0], d[:, 1] / 20.0  # bar nm over two faces -> mN/m
    g = g[t >= 2000]
    h = len(g) // 2
    return float(g[:h].mean()), float(g[h:].mean())


def main():
    res = {}
    for run in ["N09", "N16", "N25", "N36", "N49"]:
        r = analyse(os.path.join(HERE, f"{run}_frames.gro"), "PFH", 1, 2000.0)
        late = [x for x in r if x["t"] >= 6000]
        early = [x for x in r if x["t"] < 6000]
        res[run] = dict(kind="neutral", per_face=late[0]["n"],
                        largest_early=np.mean([x["largest"] for x in early]),
                        largest_late=np.mean([x["largest"] for x in late]),
                        nclust_late=np.mean([x["nclust"] for x in late]),
                        cover_late=np.mean([x["cover"] for x in late]),
                        tension_halves=tension_halves(run))
    r = analyse(os.path.join(HERE, "C36_frames.gro"), "PFO", 1, 2000.0)
    late = [x for x in r if x["t"] >= 11000]
    early = [x for x in r if x["t"] < 11000]
    res["C36"] = dict(kind="anion, Na+", per_face=late[0]["n"],
                      largest_early=np.mean([x["largest"] for x in early]),
                      largest_late=np.mean([x["largest"] for x in late]),
                      nclust_late=np.mean([x["nclust"] for x in late]),
                      cover_late=np.mean([x["cover"] for x in late]),
                      tension_halves=tension_halves("C36"))
    lines = [f"cluster cutoff {RC} nm on head carbons (lateral, periodic); cover = fraction of {CELL} nm cells holding PFOA",
             "late = second half of the analysed window (neutral 6-10 ns, anion 11-20 ns)",
             "run   kind         N/face  largest(early) largest(late) clusters(late) cover(late)  gamma 1st/2nd half (mN/m)"]
    for k, v in res.items():
        lines.append(f"{k:5s} {v['kind']:12s} {v['per_face']:5d}   {v['largest_early']:.2f}          {v['largest_late']:.2f}"
                     f"          {v['nclust_late']:5.1f}         {v['cover_late']:.2f}        "
                     f"{v['tension_halves'][0]:.2f} / {v['tension_halves'][1]:.2f}")
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, "raft_summary.txt"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, "raft_summary.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
