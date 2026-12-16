"""Fine beta_p scan (0.65 to 1.15) of the delta = +0.33 broadened-current family (same definition as
run_q0.py) to locate the Mercier onset, keeping only converged equilibria. Writes out/mercier_pos_fine.json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mhd_local as ml
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics
from run_main import X, R0, A, B0, IP, KAPPA
Pl = np.polynomial.Polynomial; H = 0.1
FF = (Pl([-H, 0, 1]) * Pl(PolyProfiles.power(4, 1))).coef
b = MillerBoundary(R0, A, KAPPA, 0.33)
eq = solve_equilibrium(b, 257, IP, 0.65, B0, PolyProfiles(PolyProfiles.power(1, 1), FF), R0=R0, a=A)
AP, CF = eq.meta["a_p"], eq.meta["c_F"]; JF = AP * R0**2 * Pl([1.0, -1.0]) + CF * Pl(FF)
m = (X >= 0.05) & (X <= 0.95); rows = []
for bp in np.arange(0.70, 1.16, 0.05):
    PR = PolyProfiles(PolyProfiles.power(1, 1), (JF - AP * (bp / 0.65) * R0**2 * Pl([1.0, -1.0])).coef)
    try:
        e = solve_equilibrium(b, 257, IP, bp, B0, PR, R0=R0, a=A); d, _, _ = diagnostics(e)
        P = ml.profiles(ml.from_solver(e, PR), X, ntheta=512, R0=R0, B0=B0)
        r = dict(betap=float(bp), betaN=d["betaN"], q0=d["q0"], converged=bool(e.meta["final_change"] < 1e-8),
                 DM_min=float(P["DM"][m].min()), DM_min_psiN=float(X[m][np.argmin(P["DM"][m])]))
    except ValueError as ex:
        r = dict(betap=float(bp), note="no valid equilibrium (F^2 < 0)")
    rows.append(r); print(r, flush=True)
json.dump(rows, open(os.path.join(os.path.dirname(HERE), "out", "mercier_pos_fine.json"), "w"), indent=1)
