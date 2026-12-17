"""Animation, figure and counter-ion comparison for one coverage job.

Usage: python 33_job_report.py <job folder> <figure folder> [ns to discard, default 5]
Needs rep_sel.gro (PFOA + Na, every 20 ps), rep_gif.gro (PFOA + Na + water O, every 100 ps) and cov_dens.xvg.
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import PillowWriter

job, figdir = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
skip = float(sys.argv[3]) if len(sys.argv) > 3 else 5.0
name = os.path.basename(job)
os.chdir(job)
ION = os.environ.get("ION", "NA")
Z = 2 if ION == "CA" else 1  # counter-ion valence
LB = 0.715  # Bjerrum length in water (nm), the value the model uses


def frames(path):
    with open(path) as f:
        while True:
            title = f.readline()
            if not title:
                return
            n = int(f.readline())
            L = [f.readline() for _ in range(n)]
            box = np.array([float(v) for v in f.readline().split()[:3]])
            t = float(title.split("t=")[1].split()[0]) / 1000.0
            res = np.array([l[5:10].strip() for l in L])
            atom = np.array([l[10:15].strip() for l in L])
            xyz = np.array([(float(l[20:28]), float(l[28:36]), float(l[36:44])) for l in L])
            yield t, res, atom, xyz, box


def plate_fraction(x, mu, h):
    """Poisson-Boltzmann, counter-ions only between two charged planes 2h apart:
    fraction of one plane's counter-ions lying within x of it."""
    lo, hi = 1e-9, np.pi / 2 - 1e-12
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if mid * np.tan(mid) < h / mu else (lo, mid)
    a = 0.5 * (lo + hi)
    return 1 - np.tan(a * (1 - np.clip(x, 0, h) / h)) / np.tan(a)


assert abs(plate_fraction(0.0, 0.2, 50)) < 1e-9 and abs(plate_fraction(50, 0.2, 50) - 1) < 1e-9
assert abs(plate_fraction(0.2, 0.2, 500) - 0.5) < 0.01  # wide gap reduces to x / (x + mu)

d = np.loadtxt("cov_dens.xvg", comments=["#", "@"])
zw, rw = d[:, 0], d[:, 1]
inside = zw[rw > 0.5 * rw.max()]
mid = 0.5 * (inside.min() + inside.max())
bulk = np.median(rw[np.abs(zw - mid) < 1.0])


def cross(rising):
    idx = [i for i in range(len(zw) - 1)
           if ((rw[i] < bulk / 2 <= rw[i + 1]) if rising else (rw[i] >= bulk / 2 > rw[i + 1]))
           and (zw[i] < mid) == rising]
    i = idx[-1] if rising else idx[0]
    return zw[i] + (bulk / 2 - rw[i]) * (zw[i + 1] - zw[i]) / (rw[i + 1] - rw[i])


z_lo, z_hi = cross(True), cross(False)

bins = np.arange(-1.0, 2.05, 0.05)
centres = 0.5 * (bins[1:] + bins[:-1])
dist = np.linspace(0, 1.6, 161)
hist = {k: np.zeros(len(centres)) for k in ("head", "tail", "na")}
cum = np.zeros(len(dist))
T, CONTACT, TILT, angles, half_gap, na_touch, per_na = [], [], [], [], [], [], []
nframes = 0
for t, res, atom, x, box in frames("rep_sel.gro"):
    p = x[res == "PFO"].reshape(-1, 25, 3)
    nm = atom[res == "PFO"][:25]
    hi = np.where(np.isin(nm, ["C", "O", "O1"]))[0]
    ti = np.where(np.isin(nm, ["C1", "C2", "C3", "C4", "C5", "C6", "C7"]))[0]
    assert len(hi) == 3 and len(ti) == 7
    w = np.array([12.01 if a == "C" else 15.999 for a in nm[hi]])
    head = (p[:, hi] * w[None, :, None]).sum(1) / w.sum()
    v = p[:, ti].mean(1) - head
    v -= box * np.round(v / box)
    zh = head[:, 2] % box[2]
    top = zh > mid
    ang = np.degrees(np.arccos(np.clip(np.where(top, 1, -1) * v[:, 2] / np.linalg.norm(v, axis=1), -1, 1)))
    na = x[res == ION]
    dd = p[:, hi][:, :, None, :] - na[None, None, :, :]
    dd -= box * np.round(dd / box)
    close = np.linalg.norm(dd, axis=3).min(1) < 0.35  # (PFOA, Na)
    T.append(t)
    CONTACT.append(close.any(1).mean())
    TILT.append(ang.mean())
    if t < skip:
        continue
    nframes += 1
    angles.extend(ang)
    touching = close.any(0)
    na_touch.append(touching.mean())
    if touching.any():  # average only over frames with a contact; empty frames are not "0 heads per ion"
        per_na.append(close[:, touching].sum(0).mean())
    zn = na[:, 2] % box[2]
    for key, z in (("head", zh), ("tail", p[:, ti, 2].ravel() % box[2]), ("na", zn)):
        s = np.where(z > mid, z_hi - z, z - z_lo)
        hist[key] += np.histogram(s, bins)[0]
    planes = {True: zh[top].mean(), False: zh[~top].mean()}
    half_gap.append(0.5 * (planes[True] - planes[False]))
    for side in (True, False):
        mine = zn[(zn > mid) == side]
        below = (planes[side] - mine) if side else (mine - planes[side])  # positive = into the water
        cum += Z * (below[None, :] < dist[:, None]).sum(1) / (top == side).sum() / 2
    nmol, area = len(p), box[0] * box[1]
cum /= nframes
per_surface = nmol / 2
h = float(np.mean(half_gap))
mu = area / (2 * np.pi * LB * Z * per_surface)  # Gouy-Chapman length
pb = plate_fraction(dist, mu, h)

lines = [f"counter-ion {ION}, valence {Z} ('Na+' below means this ion; fractions count its charge)",
         f"job {name}: {nmol} PFOA, {nframes} frames after {skip:g} ns",
         f"head planes {2 * h:.2f} nm apart; area per PFOA {area / per_surface:.2f} nm2; Gouy-Chapman length {mu:.3f} nm",
         "Na+ fraction (per PFOA charge) found from the vapour side down to a distance below the mean head plane:",
         "  distance(nm)   MD     point-ion Poisson-Boltzmann"]
for q in (0.0, 0.2, 0.35, 0.5, 0.7, 1.0, 1.5):
    i = int(round(q * 100))
    lines.append(f"  {q:5.2f}        {cum[i]:.2f}    {pb[i]:.2f}")
lines += [f"heads with a Na+ within 0.35 nm: {np.mean([c for t, c in zip(T, CONTACT) if t >= skip]):.3f}",
          f"Na+ ions within 0.35 nm of any head: {np.mean(na_touch):.3f}",
          f"heads touched by each such Na+: {np.mean(per_na):.2f}",
          f"tilt: mean {np.mean(angles):.1f} deg, standard deviation {np.std(angles):.1f} deg"]
print("\n".join(lines))
open("report_numbers.txt", "w").write("\n".join(lines) + "\n")

os.makedirs(figdir, exist_ok=True)
fig, ax = plt.subplots(2, 2, figsize=(10, 7.2), dpi=130)
a = ax[0, 0]
s = np.where(zw > mid, z_hi - zw, zw - z_lo)
o = np.argsort(s)
a.plot(s[o], rw[o] / bulk, color="#94a3b8", lw=1, label="water (relative to bulk)")
for key, c, lab, per in (("head", "#dc2626", "PFOA head", 1), ("na", "#2563eb", "Na+", 1), ("tail", "#374151", "PFOA tail carbons / 7", 7)):
    a.plot(centres, hist[key] / nframes / (2 * area * 0.05) / per, color=c, label=lab)
a.set_xlim(-1, 2)
a.set_xlabel("depth below water Gibbs surface (nm)")
a.set_ylabel("number density (nm$^{-3}$); water relative")
a.set_title("(a) who sits where")
a.legend(fontsize=7, frameon=False)
a = ax[0, 1]
a.plot(dist, cum, color="#2563eb", label="MD")
a.plot(dist, pb, "--", color="#111827", label="point-ion Poisson-Boltzmann")
a.set_xlabel("distance below mean head plane (nm)")
a.set_ylabel("fraction of PFOA charge covered by Na+")
a.set_ylim(0, 1.05)
a.set_title("(b) where the counter-ions are")
a.legend(fontsize=8, frameon=False)
a = ax[1, 0]
a.hist(angles, bins=np.arange(0, 121, 4), density=True, color="#6b7280")
a.axvline(np.mean(angles), color="#dc2626", label=f"{name} mean {np.mean(angles):.0f} deg")
a.axvline(48.3, color="#111827", ls="--", label="one PFOA mean 48 deg")
a.set_xlabel("tilt from upright (deg)")
a.set_ylabel("probability density")
a.set_title("(c) tilt of every molecule")
a.legend(fontsize=8, frameon=False)
a = ax[1, 1]
a.plot(T, CONTACT, color="#2563eb", lw=0.6)
a.set_ylim(0, 0.7)
a.set_xlabel("time (ns)")
a.set_ylabel("heads touching Na+", color="#2563eb")
a.axvspan(0, skip, color="#e5e7eb", alpha=0.6)
b = a.twinx()
b.plot(T, TILT, color="#dc2626", lw=0.6)
b.set_ylim(0, 60)
b.set_ylabel("mean tilt (deg)", color="#dc2626")
a.set_title("(d) drift check (grey = discarded)")
fig.tight_layout()
fig.savefig(os.path.join(figdir, f"{name}_analysis.png"))
plt.close(fig)

mov = list(frames("rep_gif.gro"))
fig, ax = plt.subplots(1, 2, figsize=(9, 4.6), dpi=80)
writer = PillowWriter(fps=10)
with writer.saving(fig, os.path.join(figdir, f"{name}_trajectory.gif"), dpi=80):
    for t, res, atom, x, box in mov:
        x = x % box
        water = x[res == "SOL"]
        na = x[res == ION]
        pf = x[res == "PFO"]
        an = atom[res == "PFO"]
        ishead = np.isin(an, ["C", "O", "O1"])
        carbon = np.array([n.startswith("C") for n in an]) & ~ishead
        for a in ax:
            a.cla()
        a = ax[0]
        a.scatter(water[::2, 0], water[::2, 2], s=1, c="#cbd5e1")
        a.scatter(pf[carbon, 0], pf[carbon, 2], s=7, c="#374151")
        a.scatter(pf[ishead, 0], pf[ishead, 2], s=7, c="#dc2626")
        a.scatter(na[:, 0], na[:, 2], s=14, c="#2563eb")
        a.set_xlim(0, box[0]); a.set_ylim(4, 12); a.set_aspect("equal")
        a.set_title(f"side view  {t:.1f} ns"); a.set_xlabel("x (nm)"); a.set_ylabel("z (nm)")
        a = ax[1]
        up_p = pf[:, 2] > mid
        up_n = na[:, 2] > z_hi - 0.7  # Na near the upper surface only
        a.scatter(pf[carbon & up_p, 0], pf[carbon & up_p, 1], s=10, c="#374151", alpha=0.6)
        a.scatter(pf[ishead & up_p, 0], pf[ishead & up_p, 1], s=14, c="#dc2626")
        a.scatter(na[up_n, 0], na[up_n, 1], s=22, c="#2563eb")
        a.set_xlim(0, box[0]); a.set_ylim(0, box[1]); a.set_aspect("equal")
        a.set_title("top view of the upper surface"); a.set_xlabel("x (nm)"); a.set_ylabel("y (nm)")
        if t == mov[0][0]:
            fig.tight_layout()
        writer.grab_frame()
print(f"wrote {name}_analysis.png and {name}_trajectory.gif ({len(mov)} frames)")
