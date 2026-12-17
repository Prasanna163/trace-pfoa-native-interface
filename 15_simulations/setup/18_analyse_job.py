"""Analyse one M2 job: head depth below the Gibbs dividing surface, tilt, and ion profiles.

Usage: python 18_analyse_job.py <job folder> [equilibration ns to discard, default 1]
Writes <job>/results.txt and <job>/analysis.png.
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

job = sys.argv[1]; skip_ns = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
os.chdir(job)
out = []
def say(s=""):
    print(s); out.append(s)

def load(f):
    return np.loadtxt(f, comments=["#", "@"])

H, T = load("head_com.xvg"), load("tail_com.xvg")
t = H[:, 0] / 1000.0
keep = t >= skip_ns
t, head, tail = t[keep], H[keep, 1:4], T[keep, 1:4]

# Gibbs dividing surfaces: half the bulk water density, on each side of the slab
d = load("dens_SOL.xvg"); z, rho = d[:, 0], d[:, 1]
mid = z[np.argmax(rho)] if rho.max() > 0 else 8.0
mid = 0.5 * (z[rho > 0.5 * rho.max()].min() + z[rho > 0.5 * rho.max()].max())
bulk = np.median(rho[np.abs(z - mid) < 1.0]); half = 0.5 * bulk
def cross(i):
    return z[i] + (half - rho[i]) * (z[i + 1] - z[i]) / (rho[i + 1] - rho[i])
up = [i for i in range(len(z) - 1) if rho[i] < half <= rho[i + 1] and z[i] < mid]
dn = [i for i in range(len(z) - 1) if rho[i] >= half > rho[i + 1] and z[i] > mid]
z_lo, z_hi = cross(up[-1]), cross(dn[0])
say(f"job {os.path.basename(os.path.abspath(job))}; frames used {len(t)} ({t[0]:.1f} to {t[-1]:.1f} ns, first {skip_ns} ns discarded)")
say(f"bulk water {bulk:.0f} kg/m3; Gibbs surfaces at z = {z_lo:.2f} and {z_hi:.2f} nm")

# head depth below the nearer surface (positive = in the water), tilt from the surface normal
depth = np.where(head[:, 2] > mid, z_hi - head[:, 2], head[:, 2] - z_lo)
v = tail - head
up_sign = np.where(head[:, 2] > mid, 1.0, -1.0)          # tail toward air = positive
cos_t = up_sign * v[:, 2] / np.linalg.norm(v, axis=1)
adsorbed = depth < 1.0

def block_err(x, nb=5):
    b = np.array_split(x, nb); m = np.array([bb.mean() for bb in b])
    return m.std(ddof=1) / np.sqrt(nb), m

say("")
say(f"fraction of frames with head within 1 nm of a surface (adsorbed): {adsorbed.mean():.2f}")
e, m = block_err(depth)
say(f"head depth below Gibbs surface: mean {depth.mean():.2f} nm +/- {e:.2f} (5-block error); median {np.median(depth):.2f}; "
    f"10-90% {np.percentile(depth,10):.2f} to {np.percentile(depth,90):.2f}")
say(f"   block means: {' '.join(f'{x:.2f}' for x in m)}")
e, m = block_err(cos_t)
say(f"tilt: <cos> {cos_t.mean():.2f} +/- {e:.2f} (1 = upright tail-to-air, 0 = flat, -1 = tail into water); "
    f"mean angle from normal {np.degrees(np.arccos(np.clip(cos_t,-1,1))).mean():.0f} deg")
say(f"   block means: {' '.join(f'{x:.2f}' for x in m)}")

# ion number-density profiles relative to the nearer surface, if present
prof = {}
for ion in ("NA", "CL"):
    f = f"dens_{ion}.xvg"
    if os.path.exists(f):
        di = load(f); zi, ni = di[:, 0], di[:, 1]
        dist = np.where(zi > mid, z_hi - zi, zi - z_lo)    # depth below nearer surface
        bins = np.arange(-0.5, 2.51, 0.1)
        idx = np.digitize(dist, bins)
        prof[ion] = (bins[:-1] + 0.05, np.array([ni[idx == k].mean() if np.any(idx == k) else np.nan for k in range(1, len(bins))]))
if "CL" in prof:
    for ion, (x, y) in prof.items():
        bulk_n = np.nanmean(y[(x > 1.5) & (x < 2.5)])
        rel = y / bulk_n
        say(f"{ion}: bulk {bulk_n:.2f} /nm3; relative density at depth 0.0-0.3 nm: {np.nanmean(rel[(x >= 0) & (x < 0.3)]):.2f}, "
            f"0.3-0.6 nm: {np.nanmean(rel[(x >= 0.3) & (x < 0.6)]):.2f}, 0.6-1.0 nm: {np.nanmean(rel[(x >= 0.6) & (x < 1.0)]):.2f}")

fig, ax = plt.subplots(1, 4 if prof and "CL" in prof else 3, figsize=(14 if "CL" in prof else 11, 3.4))
ax[0].plot(t, depth, lw=0.6, color="#dc2626"); ax[0].axhline(0, color="k", lw=0.5)
ax[0].set_xlabel("time (ns)"); ax[0].set_ylabel("head depth below surface (nm)"); ax[0].set_title("head depth vs time")
ax[1].hist(depth, bins=50, color="#dc2626", alpha=0.75); ax[1].axvline(0, color="k", lw=0.5)
ax[1].set_xlabel("head depth (nm)"); ax[1].set_title("head depth distribution")
ax[2].hist(cos_t, bins=40, range=(-1, 1), color="#374151", alpha=0.75)
ax[2].set_xlabel("cos(tilt)  (1 = tail to air)"); ax[2].set_title("orientation")
if "CL" in prof:
    for ion, c in (("NA", "#2563eb"), ("CL", "#16a34a")):
        x, y = prof[ion]; bulk_n = np.nanmean(y[(x > 1.5) & (x < 2.5)])
        ax[3].plot(x, y / bulk_n, color=c, label=ion)
    ax[3].axhline(1, color="grey", lw=0.5, ls=":"); ax[3].axvline(0, color="k", lw=0.5)
    ax[3].set_xlabel("depth below surface (nm)"); ax[3].set_ylabel("density / bulk"); ax[3].legend(); ax[3].set_title("ions near the surface")
fig.tight_layout(); fig.savefig("analysis.png", dpi=110)
open("results.txt", "w").write("\n".join(out) + "\n")
