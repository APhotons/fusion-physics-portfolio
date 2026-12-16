"""gwb.py : ripple amplitude check, div B check and Goldston-White-Boozer threshold maps."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from alphas import load, M, Q, V_ALPHA
import fastfield as ff
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'out2')
NC = 18
res = {}
for mach in ('sparc', 'iter'):
    f = load(mach); d = f.d
    r = {}
    prm, sp, geo = ff.pack(f, 0.01, NC)
    R_out = prm[4]; ws = ff.scratch(); B = np.empty(3); J = np.empty((3, 3))
    # 1. measured ripple at outboard LCFS midplane and at the axis, delta0 = 1%
    for lab, Rq in (('edge', R_out - 1e-6), ('axis', f.R_axis)):
        Bm = []
        for ph in np.linspace(0, 2 * np.pi / NC, 200):
            ff.field_jac(prm, sp, Rq, ph, f.Z_axis, B, J, ws); Bm.append(np.linalg.norm(B))
        Bm = np.array(Bm)
        r[f'ripple_measured_{lab}_delta0_1pct'] = float((Bm.max() - Bm.min()) / (Bm.max() + Bm.min()))
        r[f'ripple_formula_{lab}_delta0_1pct'] = float(0.01 * (Rq / R_out) ** NC * prm[1] / (Rq * np.hypot(*[0, 1])) * Rq / prm[1])
    # 2. div B using the analytic Jacobian: (1/R) d(R B_R)/dR + (1/R) dB_phi/dphi + dB_Z/dZ
    rng = np.random.default_rng(3); worst = 0.0; scale = 0.0
    for i in range(2000):
        Rq = rng.uniform(f.Rb.min(), f.Rb.max()); Zq = rng.uniform(f.Zb.min(), f.Zb.max()); ph = rng.uniform(0, 6.3)
        ff.field_jac(prm, sp, Rq, ph, Zq, B, J, ws)
        div = B[0] / Rq + J[0, 0] + J[1, 1] / Rq + J[2, 2]
        worst = max(worst, abs(div)); scale = max(scale, np.abs(J).max())
    r['divB_max_T_per_m'] = worst; r['max_field_gradient_T_per_m'] = scale
    # 3. GWB threshold on the outboard midplane (deeply trapped banana tips sit near theta = 0)
    s = np.linspace(0.05, 0.99, 95)
    Rm = f.outboard_R(s); rm = Rm - f.R_axis; eps = rm / f.R_axis
    q = np.interp(s, d['xq'], d['q'])
    dqdr = np.gradient(q, rm)
    Bm = f.Bmag(Rm, np.full_like(Rm, f.Z_axis))
    rho = M * V_ALPHA / (Q * Bm)
    dGWB = (eps / (np.pi * NC * q)) ** 1.5 / (rho * dqdr)
    rows = {}
    for d0 in (0.001, 0.003, 0.01):
        dl = d0 * (Rm / R_out) ** NC
        above = dl > dGWB
        rows[str(d0)] = dict(psiN_onset=float(s[np.argmax(above)]) if above.any() else None,
                             R_onset=float(Rm[np.argmax(above)]) if above.any() else None)
        # ripple-well parameter alpha* = eps |sin th| / (N q delta) < 1 means local wells; report the
        # poloidal half-width (from the outboard midplane) of the well region at psiN 0.9 and 0.5
        for sv in (0.5, 0.9):
            th, rr, Rs, Zs = f.trace_surface(sv, 720)
            qs = float(np.interp(sv, d['xq'], d['q']))
            alpha = (rr / f.R_axis) * np.abs(np.sin(th)) / (NC * qs * d0 * (Rs / R_out) ** NC)
            rows[str(d0)][f'well_fraction_of_surface_psiN{sv}'] = float(np.mean(alpha < 1))
    r['gwb'] = dict(psiN=s.tolist(), R=Rm.tolist(), delta_GWB=dGWB.tolist(), q=q.tolist(), rho=rho.tolist(),
                    onset=rows, R_out=float(R_out), R_axis=float(f.R_axis))
    res[mach] = r
    print(mach, {k: v for k, v in r.items() if k != 'gwb'}, rows, flush=True)
json.dump(res, open(os.path.join(OUT, 'ripple_checks.json'), 'w'), indent=1)
