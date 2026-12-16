"""gwb2.py : ripple-field checks, ripple-well test and Goldston-White-Boozer (GWB) threshold.

1. Ripple amplitude actually produced by the field model, at the outboard LCFS and on the axis.
2. div B of the 3D field (analytic Jacobian).
3. Ripple wells. Along a field line |B| has a local minimum inside one ripple period when the
   parallel gradient b.grad|B| changes sign as phi runs over 2 pi / N. I test that directly on a
   grid of points on flux surfaces and compare with the textbook criterion
       alpha_rw = eps |sin theta| / (N q delta) < 1     (wells exist)
   using eps = r / R_axis (r = distance from the magnetic axis), theta = geometric angle about the
   axis, q of the surface and the local delta(R) of the model.
4. GWB stochastic threshold (Goldston, White and Boozer, Phys. Rev. Lett. 47, 647 (1981)):
       delta_GWB = (eps / (pi N q))^(3/2) / (rho q')
   rho = v / Omega for the full 3.5 MeV speed, q' = dq/dr, all evaluated on the outboard midplane
   of each surface. Banana-tip orbits on a surface are taken as stochastic where the local ripple
   delta(R, Z) exceeds delta_GWB(psiN). The O(1) coefficient is the commonly quoted form; I have
   not checked it against the original paper's derivation, and later work (e.g. ITER Physics Basis
   1999, ch. 5) uses calibrated variants.
"""
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from alphas import load, M, Q, V_ALPHA
import fastfield as ff
OUT = os.path.join(os.path.dirname(HERE), 'out')
NC = 18
DELTAS = [0.001, 0.003, 0.005, 0.01, 0.02]


def gradB_par(prm, sp, R, ph, Z, B, J, ws):
    ff.field_jac(prm, sp, R, ph, Z, B, J, ws)
    Bm = np.sqrt(B @ B)
    gR = (B @ J[:, 0]) / Bm; gP = (B @ J[:, 1]) / Bm / R; gZ = (B @ J[:, 2]) / Bm
    return (B[0] * gR + B[1] * gP + B[2] * gZ) / Bm


def gwb_profile(f):
    d = f.d
    s = np.linspace(0.05, 0.98, 187)   # q(psiN) table is clamped past ~0.99
    Rm = f.outboard_R(s); rm = Rm - f.R_axis; eps = rm / f.R_axis
    q = np.interp(s, d['xq'], d['q'])
    dqdr = np.gradient(q, rm)
    Bm = f.Bmag(Rm, np.full_like(Rm, f.Z_axis))
    rho = M * V_ALPHA / (Q * Bm)
    dG = (eps / (np.pi * NC * q)) ** 1.5 / (rho * dqdr)
    return s, Rm, eps, q, dqdr, rho, dG


def main():
    res = {}
    for mach in ('sparc', 'iter'):
        f = load(mach); d = f.d
        r = {}
        prm, sp, geo = ff.pack(f, 0.01, NC)
        R_out = float(prm[4]); ws = ff.scratch(); B = np.empty(3); J = np.empty((3, 3))
        r['R_out_m'] = R_out; r['R_axis_m'] = float(f.R_axis); r['w_equiv_m'] = R_out / NC
        for lab, Rq in (('edge', R_out - 1e-6), ('axis', f.R_axis)):
            Bm = []
            for ph in np.linspace(0, 2 * np.pi / NC, 201):
                ff.field_jac(prm, sp, Rq, ph, f.Z_axis, B, J, ws); Bm.append(np.linalg.norm(B))
            Bm = np.array(Bm)
            r[f'ripple_measured_{lab}_delta0_1pct'] = float((Bm.max() - Bm.min()) / (Bm.max() + Bm.min()))
            r[f'ripple_model_{lab}_delta0_1pct'] = float(0.01 * (Rq / R_out) ** NC)
        rng = np.random.default_rng(3); worst = 0.0
        for i in range(3000):
            Rq = rng.uniform(f.Rb.min(), f.Rb.max()); Zq = rng.uniform(f.Zb.min(), f.Zb.max()); ph = rng.uniform(0, 6.3)
            ff.field_jac(prm, sp, Rq, ph, Zq, B, J, ws)
            worst = max(worst, abs(B[0] / Rq + J[0, 0] + J[1, 1] / Rq + J[2, 2]))
        r['divB_max_T_per_m'] = worst
        # ---- ripple wells: direct test vs alpha_rw
        wells = {}
        phis = np.linspace(0, 2 * np.pi / NC, 48, endpoint=False)
        for d0 in (0.003, 0.01):
            prm2 = prm.copy(); prm2[2] = d0
            rows = {}
            for sv in (0.5, 0.8, 0.95):
                th, rr, Rs, Zs = f.trace_surface(sv, 360)
                qs = float(np.interp(sv, d['xq'], d['q']))
                rr = np.hypot(Rs - f.R_axis, Zs - f.Z_axis); thg = np.arctan2(Zs - f.Z_axis, Rs - f.R_axis)
                alpha = (rr / f.R_axis) * np.abs(np.sin(thg)) / (NC * qs * d0 * (Rs / R_out) ** NC)
                num = np.zeros(Rs.size, bool)
                for i in range(Rs.size):
                    g = np.array([gradB_par(prm2, sp, Rs[i], p, Zs[i], B, J, ws) for p in phis])
                    num[i] = (g.max() > 0) and (g.min() < 0)
                pred = alpha < 1
                rows[str(sv)] = dict(q=qs, n_points=int(Rs.size), frac_well_numeric=float(num.mean()),
                                     frac_well_alpha_lt_1=float(pred.mean()), agreement=float(np.mean(num == pred)),
                                     n_disagree=int(np.sum(num != pred)),
                                     disagree_alpha_range=[float(alpha[num != pred].min()), float(alpha[num != pred].max())]
                                     if np.any(num != pred) else None,
                                     outboard_well_halfwidth_numeric_deg=float(np.degrees(np.abs(thg[num & (np.abs(thg) < np.pi / 2)]).max())) if np.any(num & (np.abs(thg) < np.pi / 2)) else 0.0,
                                     outboard_well_halfwidth_alpha_deg=float(np.degrees(np.abs(thg[pred & (np.abs(thg) < np.pi / 2)]).max())) if np.any(pred & (np.abs(thg) < np.pi / 2)) else 0.0)
            wells[str(d0)] = rows
            print(mach, d0, rows, flush=True)
        r['ripple_wells'] = wells
        # ---- GWB
        s, Rm, eps, q, dqdr, rho, dG = gwb_profile(f)
        onset = {}
        for d0 in DELTAS:
            dl = d0 * (Rm / R_out) ** NC
            above = dl > dG
            # innermost surface from which the outboard midplane is stochastic (above stays true outward)
            idx = np.where(~above)[0]
            first = (idx.max() + 1) if idx.size else 0
            onset[str(d0)] = dict(psiN_onset_outboard_midplane=float(s[first]) if first < s.size else None,
                                  R_onset=float(Rm[first]) if first < s.size else None)
        r['gwb'] = dict(formula='delta_GWB = (eps/(pi N q))^1.5 / (rho q_prime), outboard midplane values',
                        source='Goldston, White, Boozer, PRL 47, 647 (1981); coefficient as commonly quoted, not re-derived',
                        onset=onset, psiN=s.tolist(), R=Rm.tolist(), eps=eps.tolist(), q=q.tolist(),
                        dqdr=dqdr.tolist(), rho=rho.tolist(), delta_GWB=dG.tolist())
        print(mach, onset, flush=True)
        res[mach] = r
    json.dump(res, open(os.path.join(OUT, 'ripple_checks.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
