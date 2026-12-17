"""
Schematic figures for manuscript v0.3: Fig. 1 (three pictures of the interface at trace PFAS) and
Fig. 2 (structure of the charge-regulated interface and the graphical solution of the charge balance).
Run from this folder:  python fig_schematics.py
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
AN = os.path.join(HERE, "..", "..", "02_analysis")
src = open(os.path.join(AN, "regulated_interface.py"), encoding="utf-8").read()
exec(src.split('say("=" * 100)')[0])
FIG = os.path.join(HERE, "figures")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "pdf.fonttype": 42, "savefig.dpi": 300,
                     "axes.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False})
AIR, WAT, LINE = "#F4F6F8", "#DCEBF6", "#3B6E99"
NA, CL, OH, HEAD, TAIL, FL, CA = "#2F6DB5", "#3E9E5A", "#D55E00", "#C0392B", "#555555", "#9BC53D", "#E6B800"


def ion(ax, x, y, col, sign, r=0.23, fs=6.5, lw=0.6, txt=None):
    ax.add_patch(Circle((x, y), r, fc=col, ec="k", lw=lw, zorder=4))
    ax.text(x, y - 0.02, txt if txt else sign, ha="center", va="center", color="white", fontsize=fs, fontweight="bold", zorder=5)


def pfoa(ax, x, y, tilt=12, paired=False, pairfrac=None):
    """headgroup at (x, y); perfluorinated tail rising into the air"""
    n = 7; step = 0.52; ang = np.radians(90 - tilt)
    pts = [(x, y + 0.3)]
    for i in range(1, n + 1):
        d = step * i
        off = 0.17 * (1 if i % 2 else -1)
        pts.append((x + d * np.cos(ang) + off * np.sin(ang), y + 0.3 + d * np.sin(ang) - off * np.cos(ang)))
    xs, ys = zip(*pts)
    for (x0, y0) in pts[1:]:
        for s in (-1, 1):
            ax.add_patch(Circle((x0 + s * 0.22 * np.sin(ang), y0 - s * 0.22 * np.cos(ang)), 0.1, fc=FL, ec="none", zorder=3))
    ax.plot(xs, ys, color=TAIL, lw=1.6, zorder=3.5, solid_capstyle="round")
    ax.add_patch(Circle((x, y), 0.36, fc=HEAD, ec="k", lw=0.6, zorder=5))
    ax.text(x, y - 0.03, "−", ha="center", va="center", color="white", fontsize=8, fontweight="bold", zorder=6)
    if paired:
        ax.add_patch(Circle((x + 0.55, y - 0.42), 0.23, fc=NA, ec="k", lw=0.6, zorder=5, alpha=0.95))
        ax.text(x + 0.55, y - 0.44, "+", ha="center", va="center", color="white", fontsize=6.5, fontweight="bold", zorder=6)
        ax.plot([x + 0.25, x + 0.4], [y - 0.2, y - 0.3], color="k", lw=0.6, ls=(0, (1, 1)), zorder=4)
        if pairfrac:
            ax.text(x + 0.9, y - 0.75, pairfrac, fontsize=6.3, ha="left", va="top", style="italic")


def base(ax, title):
    ax.add_patch(Rectangle((0, 7), 10, 5, fc=AIR, ec="none"))
    ax.add_patch(Rectangle((0, 0), 10, 7, fc=WAT, ec="none"))
    ax.plot([0, 10], [7, 7], color=LINE, lw=1.4)
    ax.text(0.25, 11.6, "air", fontsize=7, color="#555555", va="top")
    ax.text(0.25, 0.3, "water", fontsize=7, color="#3B6E99", va="bottom")
    ax.set_xlim(0, 10); ax.set_ylim(0, 12); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, loc="left", fontsize=8.5, fontweight="bold", pad=3)


def scatter_ions(ax, rng, n, prof_na, prof_cl, excl):
    """place n cations and n anions with depth densities prof(z) (z = distance below interface, 0..7)"""
    placed = list(excl)
    for col, sign, prof, cnt in ((NA, "+", prof_na, n[0]), (CL, "−", prof_cl, n[1])):
        k = 0; tries = 0
        while k < cnt and tries < 5000:
            tries += 1
            x, z = rng.uniform(0.4, 9.6), rng.uniform(0.45, 6.5)
            if rng.uniform() > prof(z) / 2.2:
                continue
            y = 7 - z
            if any((x - a) ** 2 + (y - b) ** 2 < 0.36 for a, b in placed):
                continue
            placed.append((x, y)); ion(ax, x, y, col, sign); k += 1


def fig1():
    fig = plt.figure(figsize=(7.2, 4.15))
    gs = fig.add_gridspec(2, 3, height_ratios=[3.05, 1.0], hspace=0.08, wspace=0.08, left=0.06, right=0.995, top=0.95, bottom=0.2)
    rng = np.random.default_rng(4)
    titles = ["A   self-charging only", "B   counter-ion mass action", "C   charged native interface"]
    for j in range(3):
        ax = fig.add_subplot(gs[0, j]); base(ax, titles[j])
        hx = 6.2
        if j == 0:
            pfoa(ax, hx, 7.0)
            scatter_ions(ax, rng, (9, 8), lambda z: 1.0, lambda z: 1.0, [(hx, 7.0)])
        elif j == 1:
            pfoa(ax, hx, 7.0, paired=True, pairfrac=r"$\alpha\approx0.65$ Na$^+$")
            scatter_ions(ax, rng, (9, 8), lambda z: 1.0, lambda z: 1.0, [(hx, 7.0), (hx + 0.55, 6.58)])
        else:
            sites = [0.7, 1.9, 3.1, 4.3, 8.0, 9.3]
            for sx in sites:
                ax.add_patch(Circle((sx, 7.0), 0.21, fc=OH, ec="k", lw=0.6, zorder=5))
                ax.text(sx, 6.98, "−", ha="center", va="center", color="white", fontsize=7, fontweight="bold", zorder=6)
            ax.text(1.3, 7.55, r"OH$^-$ on sites", fontsize=6.3, color=OH)
            pfoa(ax, hx, 7.0, tilt=18)
            k = 1.1
            scatter_ions(ax, rng, (14, 4), lambda z: 1 + 1.6 * np.exp(-z / k), lambda z: 0.25 + 0.75 * (1 - np.exp(-z / k)),
                         [(s, 7.0) for s in sites] + [(hx, 7.0)])
            ax.annotate("", xy=(hx, 6.45), xytext=(hx, 5.55), arrowprops=dict(arrowstyle="-|>", lw=0.9, color=HEAD, mutation_scale=7))
            ax.text(hx - 0.55, 8.25, "anion repelled\nby the native field", fontsize=5.8, color=HEAD, va="bottom", ha="right")
        # potential profile
        pa = fig.add_subplot(gs[1, j])
        z = np.linspace(0, 6, 100)
        if j == 0:
            pa.plot(z, -0.6 * np.exp(-z / 1.0), color="k", lw=1.2)
            pa.text(3.0, -17, r"$\psi\approx0$: one adsorbed ion" + "\ncannot charge the surface", fontsize=6.3, ha="center")
        elif j == 1:
            pa.text(3.0, -14, "no explicit double layer;\nsalt enters as a reactant", fontsize=6.3, ha="center")
            pa.plot(z, 0 * z, color="k", lw=0.8, ls=":")
        else:
            for c, lw, lab in ((1.0, 1.4, "low salt"), (0.45, 1.0, "high salt")):
                pa.plot(z, -41 * np.exp(-z / c) if c == 1.0 else -16 * np.exp(-z / c), color="k", lw=lw, ls="-" if c == 1.0 else "--")
            pa.text(1.25, -21, "low salt", fontsize=6); pa.text(0.7, -7.5, "high salt", fontsize=6)
            pa.annotate(r"$\kappa^{-1}$", xy=(1.0, -41 * np.exp(-1)), xytext=(2.6, -30), fontsize=6.5, arrowprops=dict(arrowstyle="-", lw=0.5))
        pa.set_xlim(0, 6); pa.set_ylim(-48, 4); pa.axhline(0, color="#999999", lw=0.5)
        pa.set_xticks([]); pa.set_yticks([0, -40] if j == 0 else [])
        if j == 0:
            pa.set_ylabel(r"$\psi$ (mV)", fontsize=7, labelpad=1); pa.tick_params(labelsize=6)
        pa.set_xlabel("distance into water", fontsize=6.5, labelpad=1)
        eq = [r"trace: $K_\mathrm{i}=K_0$, no salt effect",
              r"$K_\mathrm{i}=\Gamma_\mathrm{max}K\,(f c_+)^{\alpha}$, any sign",
              r"$K_\mathrm{i}=K_0\,e^{-z\phi_\mathrm{nat}}$, sign-dependent"][j]
        fig.text(0.06 + j * 0.312 + 0.156, 0.095, eq, ha="center", fontsize=7.2)
    handles = [Line2D([], [], marker="o", ls="none", mfc=HEAD, mec="k", ms=7, label="PFOA headgroup"),
               Line2D([], [], marker="o", ls="none", mfc=FL, mec="none", ms=5, label=r"CF$_2$ tail"),
               Line2D([], [], marker="o", ls="none", mfc=NA, mec="k", ms=6, label=r"Na$^+$"),
               Line2D([], [], marker="o", ls="none", mfc=CL, mec="k", ms=6, label=r"Cl$^-$"),
               Line2D([], [], marker="o", ls="none", mfc=OH, mec="k", ms=5, label=r"adsorbed OH$^-$")]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=6.8, frameon=False, bbox_to_anchor=(0.5, -0.01), handletextpad=0.2)
    fig.savefig(os.path.join(FIG, "fig1_three_pictures.pdf")); plt.close(fig)


def fig2():
    fig = plt.figure(figsize=(7.2, 3.2))
    ax = fig.add_axes([0.0, 0.02, 0.52, 0.95])
    ax.set_xlim(0, 10); ax.set_ylim(0, 8.2); ax.axis("off")
    ax.add_patch(Rectangle((0, 6.0), 10, 2.2, fc=AIR, ec="none"))
    ax.add_patch(Rectangle((0, 0), 10, 6.0, fc=WAT, ec="none"))
    ax.plot([0, 10], [6.0, 6.0], color=LINE, lw=1.6)
    ax.plot([0, 10], [5.15, 5.15], color="k", lw=0.8, ls="--")
    ax.text(9.9, 5.72, r"surface plane: $\sigma_0$, $\psi_0$", ha="right", va="center", fontsize=6.3)
    ax.text(9.9, 4.9, r"shear plane: $\psi_d\approx\zeta$", ha="right", va="center", fontsize=6.3)
    ax.text(0.15, 7.9, "air", fontsize=7, color="#555555", va="top")
    # diffuse layer shading
    for i, yy in enumerate(np.linspace(5.1, 1.0, 30)):
        ax.add_patch(Rectangle((0, yy - 0.14), 10, 0.14, fc=NA, ec="none", alpha=0.12 * np.exp(-(5.1 - yy) / 1.3)))
    ax.annotate("", xy=(0.45, 5.1), xytext=(0.45, 3.8), arrowprops=dict(arrowstyle="<->", lw=0.7))
    ax.text(0.6, 4.4, r"$\kappa^{-1}$", fontsize=7)
    ax.text(0.6, 3.0, "diffuse layer: counter-ion excess\n(general Grahame equation)", fontsize=6.3, va="center")
    # site states
    sx = [2.6, 4.4, 6.2, 8.0]
    labs = [r"vacant site S", r"S–OH$^-$", r"S–H$^+$", r"S–OH–Ca$^+$"]
    for x, lab in zip(sx, labs):
        ax.add_patch(Rectangle((x - 0.32, 5.97), 0.64, 0.14, fc="#BBBBBB", ec="k", lw=0.5, zorder=3))
        ax.text(x, 7.55, lab, ha="center", fontsize=6.5)
    ax.add_patch(Circle((sx[1], 6.42), 0.25, fc=OH, ec="k", lw=0.6, zorder=4)); ax.text(sx[1], 6.4, "−", color="w", ha="center", va="center", fontsize=7, fontweight="bold", zorder=5)
    ax.add_patch(Circle((sx[2], 6.38), 0.2, fc="#7F7F7F", ec="k", lw=0.6, zorder=4)); ax.text(sx[2], 6.36, "+", color="w", ha="center", va="center", fontsize=6.5, fontweight="bold", zorder=5)
    ax.add_patch(Circle((sx[3], 6.42), 0.25, fc=OH, ec="k", lw=0.6, zorder=4)); ax.text(sx[3], 6.4, "−", color="w", ha="center", va="center", fontsize=7, fontweight="bold", zorder=5)
    ax.add_patch(Circle((sx[3] + 0.0, 6.95), 0.27, fc=CA, ec="k", lw=0.6, zorder=4)); ax.text(sx[3], 6.93, "2+", color="k", ha="center", va="center", fontsize=5.5, fontweight="bold", zorder=5)
    rx = [r"$x_\mathrm{OH}=K_\mathrm{OH}a_\mathrm{OH}e^{-\phi_0}$", r"$x_\mathrm{H}=K_\mathrm{H}a_\mathrm{H}e^{+\phi_0}$",
          r"$x_\mathrm{Ca}=K_\mathrm{Ca}a_\mathrm{Ca}e^{+2\phi_0}$"]
    ax.text(0.15, 1.35, "    ".join(rx), fontsize=6.0, va="bottom")
    # PFOA at the surface plane
    hx = 5.3
    ax.add_patch(Circle((hx, 5.72), 0.24, fc=HEAD, ec="k", lw=0.6, zorder=5)); ax.text(hx, 5.7, "−", color="w", ha="center", va="center", fontsize=7, fontweight="bold", zorder=6)
    ax.plot([hx, hx + 0.15, hx - 0.05, hx + 0.2, hx + 0.0], [5.95, 6.4, 6.8, 7.15, 7.0 + 0.0], color=TAIL, lw=1.4, zorder=4)
    ax.text(hx, 3.95, "trace PFOA:\n" + r"$K_\mathrm{i}=K_0e^{-\phi_0}$", fontsize=6.3, ha="center", color=HEAD)
    ax.text(0.15, 0.25, r"$\sigma_0 = FN_s\,\dfrac{x_\mathrm{OH}(1-x_\mathrm{Ca})-x_\mathrm{H}}{1+x_\mathrm{OH}(1+x_\mathrm{Ca})+x_\mathrm{H}}$  (magnitude of negative charge)",
            fontsize=6.6, va="bottom")
    fig.text(0.01, 0.96, "a", fontsize=9, fontweight="bold")

    # (b) graphical solution
    bx = fig.add_axes([0.6, 0.15, 0.38, 0.75])
    pE4 = {"Ns": 0.0238 / 6.022e5, "Koh": 10 ** 8.52, "Kh": 10 ** 0.49, "Kca": 10 ** 3.35, "m": 1.0, "CS": np.inf}
    ph = np.linspace(0.0, 4.5, 300)
    for pH, ls, lab in ((7.0, "-", "native sites, pH 7"), (5.6, "--", "native sites, pH 5.6")):
        bx.plot(ph * KT, [native(x, pH, pE4) * 1e3 for x in ph], color=OH, lw=1.6, ls=ls, label=lab)
    cols = ["#9ecae1", "#6baed6", "#3182bd", "#08519c"]
    for c, col in zip((1e-4, 1e-3, 1e-2, 1e-1), cols):
        cc = c + 2.5e-6 + 1e-7
        sg = np.sqrt(8 * EPS * R * T * 1000 * cc) * np.sinh(ph / 2)
        bx.plot(ph * KT, sg * 1e3, color=col, lw=1.1)
        for pH, mk in ((7.0, "o"), (5.6, "s")):
            phid = solve(pH, pE4, nacl_M=c, bg_M=2.5e-6)[1]
            bx.plot(phid * KT, native(phid, pH, pE4) * 1e3, mk, ms=4, mfc="white" if pH == 5.6 else "k", mec="k", zorder=5)
        yv = sg * 1e3; xm = ph * KT
        if yv[xm <= 112][-1] > 9.2:
            i = np.argmin(abs(yv - 9.2)); bx.text(xm[i] + 1.5, 9.0, f"{c*1e3:g} mM", fontsize=6.2, color=col, ha="left")
        else:
            bx.text(100, yv[xm <= 100][-1] - 0.9, f"{c*1e3:g} mM", fontsize=6.2, color=col, ha="left")
    bx.set_xlim(0, 115); bx.set_ylim(0, 10)
    bx.set_xlabel(r"$|\psi_0|$ (mV)")
    bx.set_ylabel(r"$|\sigma|$ (mC m$^{-2}$)")
    bx.text(60, 1.0, "diffuse-layer demand\n(Grahame, rising)", fontsize=6.3, color="#3182bd")
    bx.legend(loc="center right", fontsize=6.3, frameon=False, bbox_to_anchor=(1.0, 0.62))
    bx.set_title("b  operating point = intersection", loc="left", fontsize=8.5, fontweight="bold")
    fig.savefig(os.path.join(FIG, "fig2_cr_interface.pdf")); plt.close(fig)


fig1(); fig2()
import fitz
for f in ("fig1_three_pictures", "fig2_cr_interface"):
    d = fitz.open(os.path.join(FIG, f + ".pdf")); d[0].get_pixmap(dpi=150).save(os.path.join(FIG, f + "_preview.png"))
print("done")
