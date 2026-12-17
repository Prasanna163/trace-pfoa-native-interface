"""Second-level analysis for a coverage job. Usage: python 34_job_detail.py <job> <one-molecule reference job>"""
import os
import sys
import numpy as np

job, ref = sys.argv[1], sys.argv[2]
ION = os.environ.get("ION", "NA")  # 'Na+' in the printout means this counter-ion


def frames(path):
    with open(path) as f:
        while True:
            title = f.readline()
            if not title:
                return
            n = int(f.readline())
            L = [f.readline() for _ in range(n)]
            box = np.array([float(v) for v in f.readline().split()[:3]])
            res = np.array([l[5:10].strip() for l in L])
            atom = np.array([l[10:15].strip() for l in L])
            xyz = np.array([(float(l[20:28]), float(l[28:36]), float(l[36:44])) for l in L])
            yield float(title.split("t=")[1].split()[0]) / 1000, res, atom, xyz, box


def episodes(c):
    """lengths (frames) of every continuous True stretch in each column of a (time, pair) array"""
    out = []
    for col in c.T[c.any(0)]:
        e = np.flatnonzero(np.diff(np.r_[0, col.astype(int), 0]))
        out.extend(e[1::2] - e[::2])
    return np.array(out)


assert list(episodes(np.array([[1, 1, 0, 1, 1, 1]], bool).T)) == [2, 3]

for path, label in ((job, "job"), (ref, "one PFOA")):
    g = np.loadtxt(f"{path}/det_rdf.xvg")
    cn = np.loadtxt(f"{path}/det_cn.xvg")
    for col, what in ((1, "Na+"), (2, "water O")):
        r, y = g[:, 0], g[:, col]
        win = (r > 0.18) & (r < 0.30)
        pk = np.flatnonzero(win)[np.argmax(y[win])]
        after = np.flatnonzero((r > r[pk]) & (r < 0.45))
        mn = after[np.argmin(y[after])]
        n35 = np.interp(0.35, cn[:, 0], cn[:, col])
        print(f"{label} carboxylate O - {what}: first peak {r[pk]:.3f} nm, first minimum {r[mn]:.3f} nm, neighbours within 0.35 nm per O {n35:.3f}")

T, C, H = [], [], []
CUTS = {0.30: [], 0.35: [], 0.55: []}
for t, res, atom, x, box in frames(f"{job}/det_sel.gro"):
    p = x[res == "PFO"].reshape(-1, 25, 3)
    nm = atom[res == "PFO"][:25]
    hi = np.where(np.isin(nm, ["C", "O", "O1"]))[0]
    h = p[:, hi]
    rel = h - h[:, :1]
    rel -= box * np.round(rel / box)
    w = np.array([12.01 if a == "C" else 15.999 for a in nm[hi]])
    H.append(h[:, 0] + (rel * w[None, :, None]).sum(1) / w.sum())
    dd = h[:, :, None, :] - x[res == ION][None, None, :, :]
    dd -= box * np.round(dd / box)
    md = np.linalg.norm(dd, axis=3).min(1)
    for cut in CUTS:
        CUTS[cut].append(((md < cut).any(1).mean(), (md < cut).any(0).mean()))
    C.append(md < 0.35)
    T.append(t)
T, C, H = np.array(T), np.array(C), np.array(H)
dt = (T[1] - T[0]) * 1000
for cut, v in CUTS.items():
    a, b = np.mean(v, axis=0)
    print(f"cutoff {cut:.2f} nm: heads with a Na+ {a:.3f}; Na+ with a head {b:.3f}")
ep = episodes(C.reshape(len(T), -1))
print(f"Na-head contacts at {dt:.0f} ps spacing: {len(ep)} episodes, mean {ep.mean() * dt:.0f} ps, median {np.median(ep) * dt:.0f} ps, "
      f"90th percentile {np.percentile(ep, 90) * dt:.0f} ps, longest {ep.max() * dt / 1000:.2f} ns; seen in one frame only {np.mean(ep == 1):.2f}")
ever = C.any(0)
print(f"distinct Na+ partners per head over the window: mean {ever.sum(1).mean():.1f}; heads never touched: {np.mean(~ever.any(1)):.3f}")
time_frac = C.any(2).mean(0)
print(f"per-head fraction of time touching Na+: min {time_frac.min():.2f}, median {np.median(time_frac):.2f}, max {time_frac.max():.2f}")

zm = 0.5 * (H[0, :, 2].min() + H[0, :, 2].max())
top = H[0, :, 2] > zm
print(f"molecules that changed surface: {int(((H[-1, :, 2] > zm) != top).sum())}")
for side, lab in ((top, "upper"), (~top, "lower")):
    X = H[:, side]
    rel = X[:, :, :2] - X[:, :, :2].mean(1, keepdims=True)  # remove drift of the whole layer
    out = []
    for lag_ns in (1, 5, 10):
        k = int(round(lag_ns * 1000 / dt))
        out.append(f"{lag_ns} ns {np.sqrt(((rel[k:] - rel[:-k]) ** 2).sum(2).mean()):.2f}")
    box2 = box[:2]

    def neigh(f):
        d = X[f, :, None, :2] - X[f, None, :, :2]
        d -= box2 * np.round(d / box2)
        r = np.linalg.norm(d, axis=2)
        np.fill_diagonal(r, np.inf)
        return [set(q) for q in np.argsort(r, axis=1)[:, :6]]

    kept = np.mean([len(a & b) / 6 for a, b in zip(neigh(0), neigh(len(T) - 1))])
    print(f"{lab} surface: RMS lateral displacement (nm) " + ", ".join(out)
          + f"; of 6 nearest neighbours, {kept:.2f} are still neighbours after {T[-1] - T[0]:.0f} ns (random would be {6 / (side.sum() - 1):.2f})"
          + f"; spread of head height (SD) {X[:, :, 2].std():.3f} nm")

b = np.abs(np.loadtxt(f"{job}/det_bb.xvg")[:, 2:])
print(f"backbone C-C-C-C: fraction beyond 150 deg {np.mean(b > 150):.3f}, beyond 170 deg {np.mean(b > 170):.3f}")
