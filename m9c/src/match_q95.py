"""match_q95.py : re-solve the delta = -0.33 Module 2 equilibrium with Ip lowered by
bisection until q95 matches the delta = +0.33 case (2.7258) to within 0.5 %.
Same solver, grid, beta_p (0.65) and profile shapes as gen_eq.py; only Ip changes.
Saves out/eq_negq.npz and out/match_q95.json (every bisection step logged)."""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics, GSOperator

OUT = os.path.join(os.path.dirname(HERE), "out")
R0, A, B0, KAPPA, BETAP, DELTA, NR = 6.2, 2.0, 5.3, 1.7, 0.65, -0.33, 257
PROFILES = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
target = float(np.load(os.path.join(OUT, "eq_pos.npz"))["q95"])
b = MillerBoundary(R0, A, KAPPA, DELTA)
op = GSOperator(b, NR)
log = []

def solve(Ip):
    t0 = time.time()
    eq = solve_equilibrium(b, NR, Ip, BETAP, B0, PROFILES, R0=R0, a=A, op=op)
    d, xq, q = diagnostics(eq)
    rec = dict(Ip_MA=Ip / 1e6, q0=d["q0"], q95=d["q95"], rel_err=d["q95"] / target - 1,
               iterations=eq.meta["iterations"], betap=d.get("betap"), seconds=time.time() - t0)
    log.append(rec); print(json.dumps(rec), flush=True)
    return eq, d, xq, q

lo, hi = 11.5e6, 14.0e6           # q95 falls with Ip: lo gives q95 > target, hi gives q95 < target
_, dlo, _, _ = solve(lo); _, dhi, _, _ = solve(hi)
assert dlo["q95"] > target > dhi["q95"], "bracket does not contain target"
best = None
for k in range(30):
    mid = 0.5 * (lo + hi)
    eq, d, xq, q = solve(mid)
    best = (mid, eq, d, xq, q)
    if abs(d["q95"] / target - 1) < 1e-3:     # stop well inside the 0.5 % requirement
        break
    if d["q95"] > target: lo = mid
    else: hi = mid
Ip, eq, d, xq, q = best
xF = np.linspace(0.0, 1.0, 2001)
Rb, Zb = b.curve(1024)
np.savez(os.path.join(OUT, "eq_negq.npz"), R=eq.g.R, Z=eq.g.Z, psi=eq.psi_full,
         psi_axis=eq.psi_axis, R_axis=eq.R_axis, Z_axis=eq.Z_axis, xF=xF, F=eq.F_func(xF),
         Rb=Rb, Zb=Zb, xq=xq, q=q, q0=d["q0"], q95=d["q95"], delta=DELTA, kappa=KAPPA,
         B0=B0, R0=R0, a=A, Ip=Ip)
summ = dict(delta=DELTA, nR=NR, Ip_MA=Ip / 1e6, q0=d["q0"], q95=d["q95"], q_edge=d["q_edge"],
            target_q95=target, q95_rel_err=d["q95"] / target - 1, R_axis=eq.R_axis,
            kappa95=d["kappa95"], delta95=d["delta95"], betap=d.get("betap"),
            Ip_rel_err=d.get("Ip_rel_err"), iterations=eq.meta["iterations"])
json.dump(dict(final=summ, bisection=log), open(os.path.join(OUT, "match_q95.json"), "w"), indent=1)
print("FINAL", json.dumps(summ))
