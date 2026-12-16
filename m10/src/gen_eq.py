"""gen_eq.py : regenerate the Module 2 ITER-like equilibria (delta = +0.33 and -0.33)
with the Module 2 solver and save the arrays needed by the orbit code.

Saved per case (npz): R, Z grid, psi_full (psi on the grid, extended past the boundary),
psi_axis, R_axis, Z_axis, F(psiN) table, boundary curve, Module 2 diagnostics (q0, q95).
"""
import sys, os, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics

OUT = os.path.join(os.path.dirname(HERE), "out")
os.makedirs(OUT, exist_ok=True)

R0, A, B0, IP, KAPPA, BETAP = 6.2, 2.0, 5.3, 15.0e6, 1.7, 0.65
PROFILES = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
NR = int(sys.argv[1]) if len(sys.argv) > 1 else 257

summary = {}
for tag, delta in (("pos", 0.33), ("neg", -0.33)):
    t0 = time.time()
    b = MillerBoundary(R0, A, KAPPA, delta)
    eq = solve_equilibrium(b, NR, IP, BETAP, B0, PROFILES, R0=R0, a=A)
    d, xq, q = diagnostics(eq)
    xF = np.linspace(0.0, 1.0, 2001)
    Rb, Zb = b.curve(1024)
    np.savez(os.path.join(OUT, f"eq_{tag}.npz"), R=eq.g.R, Z=eq.g.Z, psi=eq.psi_full,
             psi_axis=eq.psi_axis, R_axis=eq.R_axis, Z_axis=eq.Z_axis,
             xF=xF, F=eq.F_func(xF), Rb=Rb, Zb=Zb, xq=xq, q=q,
             q0=d["q0"], q95=d["q95"], delta=delta, kappa=KAPPA, B0=B0, R0=R0, a=A, Ip=IP)
    summary[tag] = dict(delta=delta, nR=NR, q0=d["q0"], q95=d["q95"], q_edge=d["q_edge"],
                        R_axis=eq.R_axis, kappa95=d["kappa95"], delta95=d["delta95"],
                        iterations=eq.meta["iterations"], seconds=time.time() - t0)
    print(tag, json.dumps(summary[tag]), flush=True)
json.dump(summary, open(os.path.join(OUT, "eq_summary.json"), "w"), indent=1)
