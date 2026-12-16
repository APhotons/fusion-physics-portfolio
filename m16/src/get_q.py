"""get_q.py : regenerate the Module 2 ITER-like equilibrium (delta = +0.33) with the
Module 2 Grad-Shafranov solver (copied in m3shaped/src) and map q(psiN) onto an
area-equivalent minor radius rho_A = sqrt(A(psiN)/pi), where A is the poloidal
cross-section area enclosed by the flux surface.

Output: out/q_module2.npz with rho_A [m], q, psiN, plus a_eq (area radius of boundary).
"""
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
M2 = os.path.join(HERE, "..", "..", "m3shaped", "src")
sys.path.insert(0, os.path.abspath(M2))
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics

OUT = os.path.join(HERE, "..", "out")
os.makedirs(OUT, exist_ok=True)

R0, A, B0, IP, KAPPA, BETAP, DELTA = 6.2, 2.0, 5.3, 15.0e6, 1.7, 0.65, 0.33
t0 = time.time()
b = MillerBoundary(R0, A, KAPPA, DELTA)
eq = solve_equilibrium(b, 257, IP, BETAP, B0, PROFILES := PolyProfiles(
    PolyProfiles.power(1, 1), PolyProfiles.power(2, 1)), R0=R0, a=A)
d, _, _ = diagnostics(eq)

x = np.concatenate([np.linspace(1e-4, 0.02, 20, endpoint=False), np.linspace(0.02, 1.0, 197)])
q = eq.q_profile(x, ntheta=512)
TH, r, R, Z = eq.trace(x, ntheta=1024)
# polygon area of each traced surface (shoelace)
area = 0.5 * np.abs(np.sum(R * np.roll(Z, -1, axis=1) - np.roll(R, -1, axis=1) * Z, axis=1))
rho = np.sqrt(area / np.pi)
q0 = eq.q_axis()
rho = np.concatenate([[0.0], rho]); q = np.concatenate([[q0], q]); x = np.concatenate([[0.0], x])
np.savez(os.path.join(OUT, "q_module2.npz"), rho=rho, q=q, psiN=x, a_eq=rho[-1],
         q0=q0, R0=R0, B0=B0, Ip=IP)
info = dict(q0=q0, q95=d["q95"], q_edge=float(q[-1]), a_eq_m=float(rho[-1]),
            rho_at_q1_m=float(np.interp(1.0, q, rho)), seconds=time.time() - t0)
print(json.dumps(info, indent=1))
json.dump(info, open(os.path.join(OUT, "module2_q_mapping.json"), "w"), indent=1)
