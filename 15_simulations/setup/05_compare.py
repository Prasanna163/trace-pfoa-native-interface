"""Compare settings A and B from the validation runs: density profile and surface tension.

Surface tension from the pressure tensor: gamma = (Lz/2) * (Pzz - (Pxx + Pyy)/2), per interface pair.
Reference: TIP4P/2005 at 298 K is about 60 mN/m; experiment is about 72 mN/m.
Run from the bench folder with the md env's Python.
"""
import subprocess
import numpy as np

def energies(edr):
    """Return dict of averaged terms from gmx energy, selecting the pressure tensor and box."""
    names = ["Pres-XX", "Pres-YY", "Pres-ZZ"]
    out = subprocess.run(
        ["gmx", "-quiet", "energy", "-f", edr, "-o", edr + ".xvg"],
        input=("\n".join(names) + "\n0\n").encode(), capture_output=True).stdout
    vals = {n: [] for n in names}
    for line in open(edr + ".xvg"):
        if line.startswith(("#", "@")) or not line.strip():
            continue
        cols = line.split()
        for i, n in enumerate(names):
            vals[n].append(float(cols[i + 1]))
    # no barostat, so the box is fixed: read Lz from the starting structure
    last = open("../bench/nvt.gro").readlines()[-1].split()
    vals["Box-Z"] = [float(last[2])] * len(vals["Pres-XX"])
    return {k: np.array(v) for k, v in vals.items()}

def surface_tension(edr):
    e = energies(edr)
    lz = e["Box-Z"].mean()
    d = e["Pres-ZZ"] - 0.5 * (e["Pres-XX"] + e["Pres-YY"])
    # bar * nm -> mN/m: 1 bar nm = 1e5 Pa * 1e-9 m = 1e-4 N/m = 0.1 mN/m
    gamma = 0.5 * lz * d.mean() * 0.1
    return gamma, gamma - 1.96 * 0.5 * lz * d.std() * 0.1 / np.sqrt(len(d)), gamma + 1.96 * 0.5 * lz * d.std() * 0.1 / np.sqrt(len(d))

for case in ("A", "B"):
    g, lo, hi = surface_tension(f"val_{case}.edr")
    print(f"setting {case}: surface tension {g:.1f} mN/m (95% CI {lo:.1f} to {hi:.1f})")
