"""3D view of the M2 frames: PFOA head, tail, Na+ and water oxygens, with the view rotating slowly."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import PillowWriter

RUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs", "M2_water")
os.chdir(RUN)

frames = []
with open("gif_frames.gro") as f:
    lines = f.read().splitlines()
i = 0
while i < len(lines):
    n = int(lines[i + 1].strip())
    atoms = []
    for line in lines[i + 2:i + 2 + n]:
        tok = line.split()
        x, y, z = float(tok[-3]), float(tok[-2]), float(tok[-1])
        if "PFO" in line:
            atoms.append(("head" if tok[1] in ("C", "O", "O1") else "tail", x, y, z))
        elif "NA" in tok[1]:
            atoms.append(("na", x, y, z))
        else:
            atoms.append(("water", x, y, z))
    frames.append(atoms)
    i += n + 3

fig = plt.figure(figsize=(6.5, 5.5), dpi=80)
ax = fig.add_subplot(projection="3d")
ax.set_xlim(0, 5); ax.set_ylim(0, 5); ax.set_zlim(3, 13)
ax.set_xlabel("x (nm)"); ax.set_ylabel("y (nm)"); ax.set_zlabel("z (nm)")
ax.set_title("PFOA at the air-water interface, 3D (M2)")
ax.set_box_aspect((5, 5, 10))
style = {"water": ("#94a3b8", 3), "tail": ("#374151", 18), "head": ("#dc2626", 30), "na": ("#2563eb", 30)}
label = {"water": "water O", "tail": "PFOA tail", "head": "PFOA head", "na": "Na+"}
txt = ax.text2D(0.02, 0.95, "", transform=ax.transAxes, fontsize=8)

def draw(k):
    ax.cla()
    ax.set_xlim(0, 5); ax.set_ylim(0, 5); ax.set_zlim(3, 13)
    ax.set_xlabel("x (nm)"); ax.set_ylabel("y (nm)"); ax.set_zlabel("z (nm)")
    ax.set_box_aspect((5, 5, 10))
    ax.view_init(elev=18, azim=30 + 2 * k)
    groups = {"water": [], "tail": [], "head": [], "na": []}
    for name, x, y, z in frames[k]:
        groups[name].append((x, y, z))
    for key, (c, s) in style.items():
        pts = groups[key][::2] if key == "water" else groups[key]
        if pts:
            xs, ys, zs = zip(*pts)
            ax.scatter(xs, ys, zs, s=s, c=c, depthshade=False, label=label[key])
    ax.legend(loc="upper left", fontsize=7, frameon=False)
    ax.text2D(0.02, 0.93, f"frame {k + 1} of {len(frames)} ({k * 0.1:.1f} ns)", transform=ax.transAxes, fontsize=8)

writer = PillowWriter(fps=8)
with writer.saving(fig, "M2_trajectory_3d.gif", dpi=80):
    for k in range(len(frames)):
        draw(k)
        writer.grab_frame()
print(f"wrote M2_trajectory_3d.gif with {len(frames)} frames")
