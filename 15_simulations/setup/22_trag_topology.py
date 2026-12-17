"""Write pfoa_trag.itp: PFOA with the fluorocarbon torsions of Trag & Zahn 2019 (J Mol Model 25:39, Table 1).
Only dihedrals whose four atoms are chain carbons (C1-C7) or F are replaced; C1 is treated as their type cf.
shortcut: C1 is bonded to the sp2 carboxyl carbon, so strictly it is GAFF2 c3; treating it as cf is the closest available match.
Torsions that involve the carboxyl C or O keep GAFF2. GROMACS funct 9: V = k(1 + cos(n phi - phase)), k = Vn/2 (Table 1 column).
Usage: python 22_trag_topology.py <in pfoa.itp> <out pfoa_trag.itp>
"""
import sys
src, dst = sys.argv[1], sys.argv[2]
TABLE = {"FCCF": [(0.0, 0.5066, 3)],
         "FCCC": [(180.0, 0.4546, 3)],
         "CCCC": [(180.0, 1.1714, 1), (180.0, 0.5695, 2), (180.0, 0.6509, 3), (0.0, 0.7063, 6)]}
lines = open(src).read().splitlines()
types, sec, out, done = {}, None, [], set()
for ln in lines:
    s = ln.strip()
    if s.startswith("["):
        sec = s
    f = s.split()
    if sec and sec.startswith("[ atoms") and f and f[0].isdigit():
        types[int(f[0])] = (f[1], f[4])                      # type, atom name
    if sec and "dihedrals" in sec and "impropers" not in sec and f and f[0].isdigit():
        ids = [int(x) for x in f[:4]]
        kind = ["F" if types[i][0] == "f" else "C" if (types[i][0] == "c3") else "X" for i in ids]
        if "X" not in kind and kind[1] == kind[2] == "C":
            key = "".join(kind) if "".join(kind) in TABLE else "".join(kind[::-1])
            if tuple(ids) not in done:
                done.add(tuple(ids))
                for ph, k, n in TABLE[key]:
                    out.append(f"{ids[0]:6d} {ids[1]:6d} {ids[2]:6d} {ids[3]:6d}      9   {ph:6.2f}   {k:.5f}   {n} ; Trag&Zahn {key}")
            continue
    out.append(ln)
open(dst, "w").write("\n".join(out) + "\n")
print(f"replaced {len(done)} chain dihedrals")
assert len(done) == 6 + 4 * 9 + 9, len(done)  # C1-C2: 2x3 (carboxyl C excluded), C2-C3..C5-C6: 3x3 each, C6-C7: 3x3
