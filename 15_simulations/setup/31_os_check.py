"""Part 1: MD ion profile vs the Onsager-Samaras (OS) formula and a sharp cut-off.
Part 2: model as published (image gain on the head only) vs image repulsion also on the diffuse-layer ions (fixed native charge)."""
import sys
import numpy as np
from scipy.integrate import solve_bvp

T, RUN = sys.argv[1:3]
LB, Z_LO, Z_HI, HEAD = 0.715, 5.53, 10.43, 0.30           # nm; surfaces from coverage_results.txt
kap = lambda c: np.sqrt(c) / 0.304                         # 1/nm, c in mol/L
W = lambda x, c: LB / (4 * x) * np.exp(-2 * kap(c) * x)    # image repulsion, kT


def folded(path):
    z, rho = np.loadtxt(path, comments=["#", "@"]).T
    mid = 0.5 * (Z_LO + Z_HI)
    dz = z[1] - z[0]
    depth = np.where(z > mid, Z_HI - z, z - Z_LO)
    bulk = rho[np.abs(z - mid) < 1.0].mean()
    use = depth < 1.5
    theta = np.clip((depth + dz / 2) / dz, 0, 1)           # sharp step at the Gibbs surface
    d_eq = np.sum((theta - rho / bulk)[use]) * dz / 2      # two surfaces
    edges = np.arange(0, 0.91, 0.1)
    prof = [rho[(depth >= a) & (depth < a + 0.1)].mean() / bulk for a in edges[:-1]]
    return d_eq, np.array(prof), bulk


res = {ion: [folded(f"{T}/{ion}_{i}.xvg") for i in range(5)] for ion in ("NA", "CL")}
c = np.mean([r[2] for v in res.values() for r in v]) / 0.6022
print(f"bulk salt in M2_salt: {c:.2f} M")
prof = {k: np.mean([r[1] for r in v], 0) for k, v in res.items()}
print("depth(nm)  Na/bulk  Cl/bulk  OS formula")
for i in range(9):
    a = 0.1 * i
    print(f"{a:.1f}-{a + 0.1:.1f}    {prof['NA'][i]:6.2f}  {prof['CL'][i]:6.2f}   {np.exp(-W(a + 0.05, c)):6.2f}")
for k, v in res.items():
    d = np.array([r[0] for r in v])
    print(f"{k}: equivalent sharp ion-free thickness {d.mean():.2f} +/- {d.std(ddof=1) / np.sqrt(5):.2f} nm (5 blocks)")
x = np.linspace(1e-5, 60, 600001)
for cc in (0.001, 0.01, 0.1, c):
    print(f"OS equivalent thickness at {cc * 1000:.0f} mM: {np.trapezoid(1 - np.exp(-W(x, cc)), x) if hasattr(np, 'trapezoid') else np.trapz(1 - np.exp(-W(x, cc)), x):.2f} nm")

# Part 2
S = 0.0037 * 1.602e-19 / (78.4 * 8.854e-12 * 1.381e-23 * 298.15) * 1e-9   # surface slope, 1/nm, for 0.0037 C/m2


def solve(cc, image):
    k = kap(cc)
    xm = np.concatenate([[0], np.geomspace(1e-3, 20 / k, 600)])
    def f(x, y):
        e = np.exp(-W(np.maximum(x, 1e-9), cc)) if image else 1.0
        return np.vstack([y[1], k * k * e * np.sinh(y[0])])
    bc = lambda a, b: np.array([a[1] + S, b[1] + k * b[0]])
    y0 = 2 * np.arcsinh(S / (2 * k))
    guess = np.vstack([y0 * np.exp(-k * xm), -k * y0 * np.exp(-k * xm)])
    s = solve_bvp(f, bc, xm, guess, tol=1e-6, max_nodes=200000)
    assert s.success, s.message
    return s, y0


rows = []
print(f"\nfixed native charge 0.0037 C/m2; head at {HEAD} nm; potentials in mV (negative surface, magnitude)")
print("salt(mM)  model(phi at 0)  with ion exclusion: at 0   at head   Ki factor new/model")
for cc in (0.001, 0.01, 0.1):
    plain, y0 = solve(cc, False)
    assert abs(plain.sol(0)[0] - y0) < 1e-3, "solver does not reproduce Gouy-Chapman"
    new, _ = solve(cc, True)
    a, h = new.sol(0)[0], new.sol(HEAD)[0]
    g = LB / (4 * HEAD) * (1 - np.exp(-2 * kap(cc) * HEAD))
    rows.append((g - y0, g - h, -y0))
    print(f"{cc * 1000:6.0f}     {25.69 * y0:8.1f}            {25.69 * a:8.1f}  {25.69 * h:8.1f}      {np.exp(y0 - h):.2f}")
r = np.array(rows)
print("\nsalt exponent dlnKi/dlnc       1->10 mM   10->100 mM")
for j, label in ((2, "mean field, fixed charge"), (0, "model: + image on head"), (1, "image on head and ions")):
    e = np.diff(r[:, j]) / np.log(10)
    print(f"{label:28s} {e[0]:8.2f} {e[1]:10.2f}")
g = [LB / (4 * HEAD) * (1 - np.exp(-2 * kap(cc) * HEAD)) for cc in (0.001, 0.01, 0.1)]
e = np.diff(g) / np.log(10)
print(f"{'image gain alone':28s} {e[0]:8.2f} {e[1]:10.2f}")
print(f"{'Picture B (Le et al.)':28s} {0.654:8.2f} {0.654:10.2f}")
