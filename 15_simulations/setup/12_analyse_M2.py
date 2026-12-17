"""M2 analysis: head depth below the air-water interface and molecular tilt, from the extracted COM tracks.

Inputs (runs/M2_water): head_com.xvg, tail_com.xvg, na_com.xvg (x y z per frame, nm) and dens.xvg (z, kg/m3).
Outputs: printed summary and analysis.png.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs", "M2_water")
os.chdir(RUN)

def load(name):
    return np.loadtxt(name, comments=["#", "@"])

head = load("head_com.xvg")[:, 1:4]
tail = load("tail_com.xvg")[:, 1:4]
na = load("na_com.xvg")[:, 1:4]
time_ns = load("head_com.xvg")[:, 0] / 1000.0
dens = load("dens.xvg")
z_bins, rho = dens[:, 0], dens[:, 1]

# interfaces: where the water density crosses half its bulk value, on either side of the slab centre
bulk = np.median(rho[(z_bins > 7.5) & (z_bins < 8.5)])
half = 0.5 * bulk
def cross(i):
    z0, z1, r0, r1 = z_bins[i], z_bins[i + 1], rho[i], rho[i + 1]
    return z0 + (half - r0) * (z1 - z0) / (r1 - r0)
# bottom surface: density rises through half-bulk below z = 8; top surface: density falls through half-bulk above z = 8
rising = np.where((rho[:-1] < half) & (rho[1:] >= half) & (z_bins[:-1] < 8.0))[0]
falling = np.where((rho[:-1] >= half) & (rho[1:] < half) & (z_bins[:-1] > 8.0))[0]
z_lo = cross(rising[-1]) if len(rising) else np.nan
z_hi = cross(falling[0]) if len(falling) else np.nan
print(f"bulk water density {bulk:.0f} kg/m3; interfaces at z = {z_lo:.2f} nm (bottom) and {z_hi:.2f} nm (top)")

# head: depth into the nearer water surface (positive = inside the water)
depth = np.minimum(head[:, 2] - z_lo, z_hi - head[:, 2])
side = np.where(head[:, 2] > 0.5 * (z_lo + z_hi), "top", "bottom")
# tilt: angle between the head->tail vector and the surface normal (z). cos ~ 1 is upright, 0 is flat.
d = tail - head
cos_t = np.abs(d[:, 2]) / np.linalg.norm(d, axis=1)
# Na+ distance from the nearer surface
na_depth = np.minimum(na[:, 2] - z_lo, z_hi - na[:, 2])

def block(x, label):
    n = len(x); h = n // 2
    print(f"  {label}: all {x.mean():.2f} +/- {x.std(ddof=1)/np.sqrt(n):.2f} (n={n}); "
          f"first half {x[:h].mean():.2f}, second half {x[h:].mean():.2f}")

print("\nPFOA head depth below the nearer surface (nm):")
block(depth, "depth")
print(f"  median {np.median(depth):.2f}, 10-90% range {np.percentile(depth,10):.2f} to {np.percentile(depth,90):.2f}")
print(f"  fraction of frames on top surface: {np.mean(side=='top'):.2f}")
print("\nTilt of the molecule, cos(angle to the surface normal) (1 = upright, 0 = flat):")
block(cos_t, "cos tilt")
print(f"  median {np.median(cos_t):.2f}")
print("\nNa+ depth below the nearer surface (nm):")
block(na_depth, "Na+ depth")

fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
ax[0].plot(time_ns, depth, lw=0.7, color="#dc2626"); ax[0].set_xlabel("time (ns)"); ax[0].set_ylabel("head depth (nm)")
ax[0].set_title("head depth vs time")
ax[1].hist(depth, bins=40, color="#dc2626", alpha=0.7); ax[1].set_xlabel("head depth (nm)"); ax[1].set_title("head depth distribution")
ax[2].hist(cos_t, bins=40, color="#374151", alpha=0.7); ax[2].set_xlabel("cos(tilt)"); ax[2].set_title("tilt distribution (1 = upright)")
fig.tight_layout(); fig.savefig("analysis.png", dpi=110)
print("\nwrote analysis.png")
