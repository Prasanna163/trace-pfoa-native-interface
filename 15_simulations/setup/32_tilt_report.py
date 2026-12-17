"""Tilt-angle statistics and figure for the single-PFOA runs. Usage: python 32_tilt_report.py   (needs head/tail_com.xvg)
Angle between head (C,O,O1 COM) -> tail (C1-C7 COM) and the outward normal of the nearer water surface."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SIM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RUNS = [("M2_surface", "TIP4P/2005, no added salt", "#2a78d6", "-"), ("M2_salt", "TIP4P/2005, 0.5 M NaCl", "#eb6834", "--"),
        ("M2_spce", "SPC/E water", "#1baf7a", "-."), ("M2_trag", "Trag-Zahn torsions", "#6250d6", ":"),
        ("M2_water", "first short run (bulk)", "#888780", "-")]
BOX = np.array([5.0, 5.0, 16.0])
fig, ax = plt.subplots(2, 1, figsize=(8.5, 7))
th = np.linspace(0, 180, 181)
ax[0].plot(th, np.sin(np.radians(th)) * np.pi / 360, color="k", lw=0.8, label="random orientation")
for job, label, col, ls in RUNS:
    d = f"{SIM}/runs/{job}"
    H = np.loadtxt(f"{d}/head_com.xvg"); Tl = np.loadtxt(f"{d}/tail_com.xvg")
    z, rho = np.loadtxt(f"{d}/{'dens.xvg' if job == 'M2_water' else 'dens_SOL.xvg'}", comments=["#", "@"]).T
    inside = z[rho > 0.5 * rho.max()]; mid = 0.5 * (inside.min() + inside.max())
    half = 0.5 * np.median(rho[np.abs(z - mid) < 1.0])
    cross = lambda i: z[i] + (half - rho[i]) * (z[i + 1] - z[i]) / (rho[i + 1] - rho[i])
    zlo = cross([i for i in range(len(z) - 1) if rho[i] < half <= rho[i + 1] and z[i] < mid][-1])
    zhi = cross([i for i in range(len(z) - 1) if rho[i] >= half > rho[i + 1] and z[i] > mid][0])
    t = H[:, 0] / 1000
    v = Tl[:, 1:4] - H[:, 1:4]
    raw = np.linalg.norm(v, axis=1)
    v -= BOX * np.round(v / BOX)
    r = np.linalg.norm(v, axis=1)
    top = H[:, 3] > mid
    cos = np.where(top, 1, -1) * v[:, 2] / r
    ang = np.degrees(np.arccos(np.clip(cos, -1, 1)))
    depth = np.where(top, zhi - H[:, 3], H[:, 3] - zlo)
    start = ang[0]
    k = t >= 1
    a, c, dp = ang[k], cos[k], depth[k]
    blocks = np.array([b.mean() for b in np.array_split(a, 5)])
    cb = np.array([b.mean() for b in np.array_split(c, 5)])
    x = c - c.mean()
    acf = np.correlate(x, x, "full")[len(x) - 1:] / (x.var() * np.arange(len(x), 0, -1))
    cut = np.argmax(acf < 0) if np.any(acf < 0) else len(acf)
    tau = (0.5 + acf[1:cut].sum()) * 10                      # ps, integrated to first zero crossing
    q = np.percentile(a, [10, 50, 90])
    print(f"{job}: frames {k.sum()} ({t[k][0]:.1f}-{t[k][-1]:.1f} ns); start angle {start:.0f}; head-tail length {r.mean():.3f} nm (range {r.min():.3f}-{r.max():.3f}; wrapped frames {(raw > 1.5).sum()})")
    print(f"  angle mean {a.mean():.1f} SD {a.std():.1f} median {q[1]:.1f} p10 {q[0]:.1f} p90 {q[2]:.1f} min {a.min():.1f} max {a.max():.1f}")
    print(f"  <cos> {c.mean():.3f} +/- {cb.std(ddof=1) / 5 ** 0.5:.3f}; angle block SE {blocks.std(ddof=1) / 5 ** 0.5:.1f}; blocks " + " ".join(f"{b:.1f}" for b in blocks))
    print(f"  S=<(3cos^2-1)/2> {np.mean(1.5 * c * c - 0.5):.3f}; bins 0-30 {np.mean(a < 30):.3f} 30-60 {np.mean((a >= 30) & (a < 60)):.3f} 60-90 {np.mean((a >= 60) & (a < 90)):.3f} >90 {np.mean(a >= 90):.3f}")
    ed = np.percentile(dp, [0, 100 / 3, 200 / 3, 100])
    thirds = [(dp >= ed[i]) & (dp <= ed[i + 1]) for i in range(3)]
    print("  depth thirds (nm : mean angle) " + "; ".join(f"{dp[m].mean():.2f} : {a[m].mean():.1f}" for m in thirds) + f"; r(depth, cos) {np.corrcoef(dp, c)[0, 1]:.2f}")
    print(f"  correlation time of cos about {tau:.0f} ps, effective samples about {(t[k][-1] - t[k][0]) * 1000 / (2 * tau):.0f}")
    ax[0].hist(a, bins=np.arange(0, 181, 6), density=True, histtype="step", color=col, ls=ls, lw=1.6, label=label)
    if job != "M2_water":
        w = 50
        ax[1].plot(t[w - 1:] - w * 0.005, np.convolve(ang, np.ones(w) / w, "valid"), color=col, ls=ls, lw=1.3, label=label)
ax[0].set_xlabel("tilt angle from the outward normal (deg)"); ax[0].set_ylabel("probability density (1/deg)"); ax[0].legend(fontsize=8, frameon=False)
ax[1].set_xlabel("time (ns)"); ax[1].set_ylabel("tilt angle, 0.5 ns running mean (deg)"); ax[1].axvspan(0, 1, color="0.9"); ax[1].legend(fontsize=8, frameon=False, ncol=2)
fig.tight_layout(); os.makedirs(f"{SIM}/figures", exist_ok=True); fig.savefig(f"{SIM}/figures/tilt_angle.png", dpi=150)
