"""Coverage-series analysis: per-molecule head depth and tilt, Na+ contacts, surface tension.

Usage: python 29_coverage_analyse.py <job folder> [ns to discard, default 5]
Needs sel.gro, cov_dens.xvg, surften.txt (made by 30_coverage_job.sh). Writes <job>/coverage_results.txt.
"""
import os
import sys
import numpy as np

job = sys.argv[1]
skip = float(sys.argv[2]) if len(sys.argv) > 2 else 5.0
os.chdir(job)
ION = os.environ.get("ION", "NA")  # counter-ion residue name
MASS = {"C": 12.01, "O": 15.999}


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
            name = np.array([l[10:15].strip() for l in L])
            xyz = np.array([(float(l[20:28]), float(l[28:36]), float(l[36:44])) for l in L])
            yield t, res, name, xyz, box


def block(x, nb=5):
    m = np.array([np.mean(b) for b in np.array_split(np.asarray(x), nb)])
    return np.mean(x), m.std(ddof=1) / np.sqrt(nb), m


out = []


def say(s):
    print(s)
    out.append(s)


has_pfoa = os.path.exists("sel.gro") and os.path.getsize("sel.gro") > 0
if has_pfoa:
    d = np.loadtxt("cov_dens.xvg", comments=["#", "@"])
    z, rho = d[:, 0], d[:, 1]
    inside = z[rho > 0.5 * rho.max()]
    mid = 0.5 * (inside.min() + inside.max())
    half = 0.5 * np.median(rho[np.abs(z - mid) < 1.0])

    def cross(i):
        return z[i] + (half - rho[i]) * (z[i + 1] - z[i]) / (rho[i + 1] - rho[i])

    up = [i for i in range(len(z) - 1) if rho[i] < half <= rho[i + 1] and z[i] < mid]
    dn = [i for i in range(len(z) - 1) if rho[i] >= half > rho[i + 1] and z[i] > mid]
    z_lo, z_hi = cross(up[-1]), cross(dn[0])

    T, DEPTH, COS, ANG, ADS, PAIR = [], [], [], [], [], []
    for t, res, name, x, box in frames("sel.gro"):
        if t < skip:
            continue
        p = x[res == "PFO"]
        nm = name[res == "PFO"][:25]
        p = p.reshape(-1, 25, 3)
        hi = np.where(np.isin(nm, ["C", "O", "O1"]))[0]
        ti = np.where(np.isin(nm, ["C1", "C2", "C3", "C4", "C5", "C6", "C7"]))[0]
        assert len(hi) == 3 and len(ti) == 7
        w = np.array([MASS[a[0]] for a in nm[hi]])
        head = (p[:, hi] * w[None, :, None]).sum(1) / w.sum()
        v = p[:, ti].mean(1) - head
        v -= box * np.round(v / box)
        zh = head[:, 2] % box[2]
        top = zh > mid
        depth = np.where(top, z_hi - zh, zh - z_lo)
        cos = np.where(top, 1.0, -1.0) * v[:, 2] / np.linalg.norm(v, axis=1)
        na = x[res == ION]
        dd = p[:, hi][:, :, None, :] - na[None, None, :, :]
        dd -= box * np.round(dd / box)
        paired = np.linalg.norm(dd, axis=3).min((1, 2)) < 0.35
        ads = depth < 1.0
        assert ads.any(), "no adsorbed PFOA in a frame"
        T.append(t)
        ADS.append(ads.mean())
        DEPTH.append(depth[ads].mean())
        COS.append(cos[ads].mean())
        PAIR.append(paired[ads].mean())
        ANG.append(np.degrees(np.arccos(np.clip(cos[ads], -1, 1))).mean())
    nmol = len(p)
    area = box[0] * box[1]
    n_surf = np.mean(ADS) * nmol / 2
    say(f"job {os.path.basename(os.getcwd())}: {nmol} PFOA, frames {len(T)} ({T[0]:.1f} to {T[-1]:.1f} ns)")
    say(f"Gibbs surfaces z = {z_lo:.2f} and {z_hi:.2f} nm")
    say(f"adsorbed per surface {n_surf:.1f} (area {area / n_surf:.2f} nm2 each, Gamma {n_surf / (area * 1e-18 * 6.022e23) * 1e6:.2f} umol/m2); "
        f"fraction adsorbed {np.mean(ADS):.3f}")
    for label, series, fmt in (("head depth (nm)", DEPTH, "{:.2f}"), ("tilt <cos>", COS, "{:.2f}"), ("Na-paired fraction", PAIR, "{:.3f}")):
        m, e, b = block(series)
        say(f"{label}: {fmt.format(m)} +/- {fmt.format(e)}; blocks " + " ".join(fmt.format(q) for q in b))
    say(f"mean tilt angle from the normal (average of per-molecule angles, as in 18_analyse_job.py): {np.mean(ANG):.0f} deg")

# surface tension: GROMACS "#Surf*SurfTen" in bar nm covers two surfaces; 1 bar nm = 0.1 mN/m
avg, err = map(float, open("surften.txt").read().split()[:2])
say(f"surface tension {avg / 2 * 0.1:.1f} +/- {err / 2 * 0.1:.1f} mN/m")
open("coverage_results.txt", "w").write("\n".join(out) + "\n")
