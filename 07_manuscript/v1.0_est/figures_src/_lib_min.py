"""Shared minimal-model helpers for the v1.0 figure scripts."""
import os, sys, json, runpy
import numpy as np
from scipy.optimize import curve_fit
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
FC = os.path.join(ROOT, "02_analysis", "checks", "fix_combinations")
sys.path.insert(0, FC)
from coh_q import Mq as M
state, curve, MEM, MW, R, T = M["state"], M["curve"], M["MEMBERS"], M["g"]["MW"], M["R"], M["T"]
KW = dict(Gm=2.47e-6, a_na=1.9, a_ca=None, Kh=15.0, prot="intrinsic")
RES = json.load(open(os.path.join(FC, "combos_results.json")))
ROWS = [r for r in RES if r["picture"] == "C-OH" and r["attraction"] == "v06" and float(r["Kh"]) == 15.0]
K0 = {r["member"]: r["K0_cm"] for r in ROWS}
V = lambda mn: (*MEM[mn][:4], K0[mn])
def Ktr(mn, cmg, na_mM, pH, ca_M=0.0):
    c = cmg / MW
    return state(V(mn), na_mM / 1000, ca_M, c, "Na", pH, **KW)["G"] / c * 100
def szk(c, g0, b, aa): return g0 - b * np.log1p(c / aa)
def bv(mn, na_M, ca_M, pH, cg):
    Pi = curve(V(mn), na_M, ca_M, "Na", pH, cg / MW / 1000, KW)
    (g0, b, aa), _ = curve_fit(szk, cg / MW, -Pi, p0=(0.0, max(Pi[-1], 1e-3) / 3, cg[len(cg) // 2] / MW), bounds=([-5, 1e-6, 1e-6], [5, 100, 1e4]), maxfev=20000)
    return b / (R * T * 1e3) / (aa + 0.1 / MW) * 1e6
