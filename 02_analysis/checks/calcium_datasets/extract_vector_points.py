"""
Read marker positions straight from the vector figures (no image digitising) and write CSVs to
05_findings/calcium_datasets/.  Axis calibration from the tick marks drawn in the same PDFs.
  Le et al. 2022, Sci Total Environ 819, 151987 (doi 10.1016/j.scitotenv.2021.151987), Fig. 1 panels A, C, E
  Alraigi et al. 2026, Colloids Surf A 732, 139214 (doi 10.1016/j.colsurfa.2025.139214), Fig. 5c (PFOA)
Run: python extract_vector_points.py
"""
import os, csv, collections
import fitz
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
OUT = os.path.join(ROOT, "05_findings", "calcium_datasets")
LIT = os.path.join(ROOT, "01_literature", "pdf")

# ---- Le 2022, page 4 ----
p = fitz.open(os.path.join(LIT, "1-s2.0-S0048969721070637-main.pdf"))[3]
# y ticks every 14.014 pt = 5 mN/m, bottom tick (25 mN/m) at frame bottom; x: 30.8 pt per decade, frame left = 1e-7 M
PANELS = {"A": (120.0, 350.16, "NaCl", {"blue": 0.0, "orange": 0.05, "lgrey": 0.1, "yellow": 0.2, "green": 0.3, "purple": 0.5}, "Na"),
          "C": (120.0, 629.3, "CaCl2", {"blue": 0.0, "red": 0.001, "lgrey": 0.01, "purple": 0.15}, "Ca"),
          "E": (336.7, 350.2, "NaCl+CaCl2", {"blue": (0.0, 0.0), "orange": (0.001, 0.0005), "grey": (0.01, 0.005), "yellow": (0.1, 0.05)}, "Na")}
TOP = {"A": 218.4, "C": 497.5, "E": 218.4}
COL = {(0.27, 0.45, 0.77): "blue", (0.93, 0.49, 0.19): "orange", (1.0, 0.75, 0.0): "yellow", (0.5, 0.5, 0.5): "grey",
       (0.44, 0.19, 0.63): "purple", (0.65, 0.65, 0.65): "lgrey", (0.75, 0.0, 0.0): "red", (0.44, 0.68, 0.28): "green"}
rows = []
for pan, (x0, ybot, salt, leg, cation) in PANELS.items():
    for g in p.get_drawings():
        r = g["rect"]
        if g["type"] != "fs" or abs(r.width - 4.5) > 0.3 or not (x0 - 3 < r.x0 < x0 + 155 and TOP[pan] - 3 < r.y0 < ybot):
            continue
        c = COL.get(tuple(round(v, 2) for v in g["fill"]))
        if c not in leg:
            continue
        cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        lgC = -7 + (cx - x0) / 30.8
        m = 10 ** (lgC % 1); e = lgC - (lgC % 1)        # snap to the nominal k x 10^n (k = 1..9) when within 3 %
        if abs(m - round(m)) / round(m) < 0.03: lgC = e + __import__("math").log10(round(m))
        s = leg[c]
        na, ca = (s, 0.0) if salt == "NaCl" else ((0.0, s) if salt == "CaCl2" else s)
        rows.append(dict(source="Le2022", panel=pan, pfoa_form=f"{cation}-PFOA salt", nacl_M=na, cacl2_M=ca,
                         pfoa_M=f"{10**lgC:.4g}", gamma_mN_m=round(25 + (ybot - cy) / 14.014 * 5, 2), T_C=20, pH="5-7 (stated range)",
                         method="pendant drop DSA30", read="vector marker centre"))
rows.sort(key=lambda d: (d["panel"], d["nacl_M"], d["cacl2_M"], float(d["pfoa_M"])))
with open(os.path.join(OUT, "le2022_fig1_ACE.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("Le 2022:", len(rows), "points")

# ---- Alraigi 2026, page 7, Fig. 5c ----
p = fitz.open(os.path.join(LIT, "1-s2.0-S0927775725031188-main.pdf"))[6]
x0, dec = 118.57, (296.98 - 118.57) / 4        # decade ticks 0.1 ... 1000 ppm
NAMES = {(0.84, 0.15, 0.16): ("DI", 0.0, 0.0), (0.17, 0.63, 0.17): ("0.06 M NaCl", 0.06, 0.0), (0.58, 0.4, 0.74): ("0.06 M CaCl2", 0.0, 0.06)}
rows = []
for g in p.get_drawings():
    r = g["rect"]
    if g["type"] != "f" or not (110 < r.x0 < 320 and 285 < r.y0 < 460) or round(r.width, 1) != 4.7:
        continue
    k = NAMES.get(tuple(round(v, 2) for v in g["fill"]))
    if k is None:
        continue
    cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
    if cx < 121 and cy > 400:      # legend swatch
        continue
    ppm = 10 ** (-1 + (cx - x0) / dec)
    rows.append(dict(source="Alraigi2026", panel="5c", pfoa_form="PFOA free acid, no pH adjustment", water=k[0], nacl_M=k[1], cacl2_M=k[2],
                     pfoa_ppm=f"{ppm:.4g}", pfoa_M=f"{ppm/414.07/1000:.4g}", gamma_mN_m=round(70 - (cy - 297.29) / 3.1285, 2),
                     T_C="21 +-1", pH="not stated (acid form)", method="Kibron Wilhelmy-type probe, 60 min", read="vector marker centre"))
rows.sort(key=lambda d: (d["water"], float(d["pfoa_ppm"])))
with open(os.path.join(OUT, "alraigi2026_fig5c_pfoa.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("Alraigi 2026:", len(rows), "points")
