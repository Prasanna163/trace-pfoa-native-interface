"""Render M2 frames (gif_frames.gro) to an animated GIF: side view (x-z) of PFOA, Na+ and water oxygens."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import PillowWriter

RUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs", "M2_water")
os.chdir(RUN)

frames = []  # per frame: list of (name, x, z)
with open("gif_frames.gro") as f:
    lines = f.read().splitlines()
i = 0
while i < len(lines):
    n = int(lines[i + 1].strip())
    atoms = []
    for line in lines[i + 2:i + 2 + n]:
        tok = line.split()
        x, z = float(tok[-3]), float(tok[-1])
        if "PFO" in line:
            name = tok[1]
            atoms.append(("head" if name in ("C", "O", "O1") else "tail", x, z))
        elif "NA" in tok[1] or tok[1] == "NA":
            atoms.append(("na", x, z))
        else:
            atoms.append(("water", x, z))
    frames.append(atoms)
    i += n + 3

fig, ax = plt.subplots(figsize=(6, 4.2), dpi=90)
ax.set_xlim(0, 5); ax.set_ylim(3, 13)
ax.set_xlabel("x (nm)"); ax.set_ylabel("z (nm)")
ax.set_aspect("equal")
ax.axhspan(3, 5.5, color="#dbeafe", alpha=0.3, lw=0)
ax.axhspan(10.5, 13, color="#f5f5f4", alpha=0.6, lw=0)
ax.set_title("PFOA at the air-water interface (M2, 0.1 ns per frame)")
sc_w = ax.scatter([], [], s=2, c="#94a3b8", label="water O")
sc_t = ax.scatter([], [], s=14, c="#374151", label="PFOA tail")
sc_h = ax.scatter([], [], s=22, c="#dc2626", label="PFOA head")
sc_n = ax.scatter([], [], s=22, c="#2563eb", label="Na+")
ax.legend(loc="upper right", fontsize=7, frameon=False)
txt = ax.text(0.02, 0.96, "", transform=ax.transAxes, fontsize=8)

def draw(k):
    atoms = frames[k]
    groups = {"water": [], "tail": [], "head": [], "na": []}
    for name, x, z in atoms:
        groups[name].append((x, z))
    for sc, key in ((sc_w, "water"), (sc_t, "tail"), (sc_h, "head"), (sc_n, "na")):
        sc.set_offsets(groups[key] if groups[key] else [[-10, -10]])
    txt.set_text(f"frame {k + 1} of {len(frames)}  ({k * 0.1:.1f} ns)")
    return sc_w, sc_t, sc_h, sc_n, txt

writer = PillowWriter(fps=8)
with writer.saving(fig, "M2_trajectory.gif", dpi=90):
    for k in range(len(frames)):
        draw(k)
        writer.grab_frame()
print(f"wrote M2_trajectory.gif with {len(frames)} frames")
