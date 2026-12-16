"""match_local_q.py : for each launch surface psiN in {0.1, 0.3, 0.6}, re-solve the
delta = -0.33 equilibrium with Ip set by bisection so that q(psiN) equals the
delta = +0.33 (15 MA) value at the same psiN to within 0.5 % (we stop at 0.1 %).
Same solver, grid, beta_p (0.65) and profile shapes as gen_eq.py and match_q95.py; only
Ip changes. q is evaluated directly at psiN with the solver's eq.q_profile for both cases.
Saves out/eq_negl{01,03,06}.npz and out/match_local_q.json (every bisection step logged)."""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics, GSOperator

OUT = os.path.join(os.path.dirname(HERE), "out")
R0, A, B0, KAPPA, BETAP, NR = 6.2, 2.0, 5.3, 1.7, 0.65, 257
PROFILES = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
XS = (0.1, 0.3, 0.6)

bp = MillerBoundary(R0, A, KAPPA, 0.33)
eqp = solve_equilibrium(bp, NR, 15.0e6, BETAP, B0, PROFILES, R0=R0, a=A, op=GSOperator(bp, NR))
targets = {x: float(eqp.q_profile([x])[0]) for x in XS}
print("targets", targets, flush=True)

b = MillerBoundary(R0, A, KAPPA, -0.33)
op = GSOperator(b, NR)
results = {}
for x in XS:
    target = targets[x]
    log = []

    def solve(Ip):
        t0 = time.time()
        eq = solve_equilibrium(b, NR, Ip, BETAP, B0, PROFILES, R0=R0, a=A, op=op)
        qx = float(eq.q_profile([x])[0])
        rec = dict(Ip_MA=Ip / 1e6, q_at_psiN=qx, rel_err=qx / target - 1,
                   iterations=eq.meta["iterations"], seconds=time.time() - t0)
        log.append(rec); print(x, json.dumps(rec), flush=True)
        return eq, qx

    lo, hi = 13.5e6, 16.5e6           # q falls with Ip
    _, qlo = solve(lo); _, qhi = solve(hi)
    assert qlo > target > qhi, "bracket does not contain target"
    best = None
    for k in range(30):
        mid = 0.5 * (lo + hi)
        eq, qx = solve(mid)
        best = (mid, eq, qx)
        if abs(qx / target - 1) < 1e-3:
            break
        if qx > target: lo = mid
        else: hi = mid
    Ip, eq, qx = best
    d, xq, q = diagnostics(eq)
    xF = np.linspace(0.0, 1.0, 2001)
    Rb, Zb = b.curve(1024)
    tag = "negl%02d" % int(round(x * 10))
    np.savez(os.path.join(OUT, f"eq_{tag}.npz"), R=eq.g.R, Z=eq.g.Z, psi=eq.psi_full,
             psi_axis=eq.psi_axis, R_axis=eq.R_axis, Z_axis=eq.Z_axis, xF=xF, F=eq.F_func(xF),
             Rb=Rb, Zb=Zb, xq=xq, q=q, q0=d["q0"], q95=d["q95"], delta=-0.33, kappa=KAPPA,
             B0=B0, R0=R0, a=A, Ip=Ip)
    results[tag] = dict(match_psiN=x, target_q=target, q_at_psiN=qx, q_rel_err=qx / target - 1,
                        Ip_MA=Ip / 1e6, q0=d["q0"], q95=d["q95"], R_axis=eq.R_axis,
                        betap=d.get("betap"), Ip_rel_err=d.get("Ip_rel_err"), bisection=log)
    print("FINAL", tag, json.dumps({k: v for k, v in results[tag].items() if k != "bisection"}), flush=True)
json.dump(dict(targets_pos_15MA=targets, cases=results), open(os.path.join(OUT, "match_local_q.json"), "w"), indent=1)
