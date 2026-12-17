"""Write the Gaussian input for D3 (PFOA anion charges) from the MD starting structure.
Usage: python 25_gaussian_inputs.py <pfoa .gro> <out .gjf>
"""
import sys
import numpy as np

L = open(sys.argv[1]).read().splitlines()
atoms = [l for l in L[2:-1] if l[5:10].strip() == "PFO"]
el = [l[10:15].strip()[0] for l in atoms]
xyz = np.array([[float(l[20:28]), float(l[28:36]), float(l[36:44])] for l in atoms]) * 10.0   # nm -> angstrom
dist = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)[np.triu_indices(len(xyz), 1)]
assert (el.count("C"), el.count("F"), el.count("O"), len(el)) == (8, 15, 2, 25), el
assert 1.1 < dist.min() < 1.6 and dist.max() < 15, (dist.min(), dist.max())              # whole molecule, sane bonds
assert (8 * 6 + 15 * 9 + 2 * 8 + 1) % 2 == 0                                             # anion is a singlet
xyz -= xyz.mean(0)
geom = "".join(f"{e:2s} {x:12.6f} {y:12.6f} {z:12.6f}\n" for e, (x, y, z) in zip(el, xyz))
head = "%chk=pfoa_d3.chk\n%nprocshared=16\n%mem=32GB\n"
esp = "Pop=MK IOp(6/33=2,6/41=10,6/42=17) Geom=AllCheck Guess=Read"
job = (head + "#p B3LYP/6-31G(d) Opt Freq\n\nPFOA anion: gas-phase optimisation and frequencies\n\n-1 1\n" + geom + "\n"
       + "--Link1--\n" + head + f"#p HF/6-31G(d) {esp}\n\n"
       + "--Link1--\n" + head + f"#p B3LYP/6-31G(d) SCRF=(SMD,Solvent=Water) {esp}\n\n")
open(sys.argv[2], "w", newline="\n").write(job)
print(f"{len(el)} atoms; shortest distance {dist.min():.3f} A; longest {dist.max():.2f} A; wrote {sys.argv[2]}")
