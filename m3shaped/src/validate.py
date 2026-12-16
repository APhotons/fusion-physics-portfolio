"""validate.py : field checks for the spline field built from the Module 2 equilibria.
1. div B relative to |grad B| scale, by centred finite differences of B (independent of
   the analytic derivative code).
2. gc_terms (grad|B|, curl b) against finite differences.
3. q from 3-D field-line tracing vs Module 2's contour-integral q (q95 and near-axis q -> q0).
"""
import sys, os, json
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from field import ShapedField

OUT = os.path.join(os.path.dirname(HERE), "out")


def divB_check(f, n=4000, h=1e-4, seed=1):
    rng = np.random.default_rng(seed)
    x = rng.uniform(0.0, 0.97, n)
    th = rng.uniform(0, 2 * np.pi, n)
    # random points inside the plasma: pick a surface, then a point on it
    R = np.empty(n); Z = np.empty(n)
    for i, (xi, ti) in enumerate(zip(np.round(x, 2), th)):
        pass
    xs = np.unique(np.round(x, 2))
    pts = []
    for xi in xs:
        if xi < 0.01:
            continue
        _, _, Rs, Zs = f.trace_surface(xi, 64)
        pts.append(np.stack([Rs, Zs], 1))
    P = np.concatenate(pts)
    R, Z = P[:, 0], P[:, 1]
    BRp = f.B_cyl(R + h, Z)[0]; BRm = f.B_cyl(R - h, Z)[0]
    BZp = f.B_cyl(R, Z + h)[2]; BZm = f.B_cyl(R, Z - h)[2]
    div = ((R + h) * BRp - (R - h) * BRm) / (2 * h * R) + (BZp - BZm) / (2 * h)
    # scale: size of the individual terms
    t1 = np.abs(((R + h) * BRp - (R - h) * BRm) / (2 * h * R))
    t2 = np.abs((BZp - BZm) / (2 * h))
    rel = np.abs(div) / np.maximum(t1 + t2, 1e-30)
    return dict(npts=int(R.size), max_abs_divB_T_per_m=float(np.abs(div).max()),
                median_term_T_per_m=float(np.median(t1 + t2)),
                max_rel=float(rel.max()), median_rel=float(np.median(rel)))


def gc_terms_check(f, h=1e-5):
    R = np.array([6.0, 7.5, 5.0, 6.8]); Z = np.array([0.3, -1.0, 1.5, 2.2])
    B, bR, bP, bZ, gR, gZ, cR, cP, cZ = f.gc_terms(R, Z)
    fdR = (f.Bmag(R + h, Z) - f.Bmag(R - h, Z)) / (2 * h)
    fdZ = (f.Bmag(R, Z + h) - f.Bmag(R, Z - h)) / (2 * h)

    def b(Rr, Zz):
        BR, Bp, BZ = f.B_cyl(Rr, Zz)
        Bm = np.sqrt(BR ** 2 + Bp ** 2 + BZ ** 2)
        return BR / Bm, Bp / Bm, BZ / Bm
    bRp, bPp, bZp = b(R + h, Z); bRm, bPm, bZm = b(R - h, Z)
    bRu, bPu, bZu = b(R, Z + h); bRd, bPd, bZd = b(R, Z - h)
    fcR = -(bPu - bPd) / (2 * h)
    fcP = (bRu - bRd) / (2 * h) - (bZp - bZm) / (2 * h)
    fcZ = bP / R + (bPp - bPm) / (2 * h)
    err = max(np.max(np.abs(gR - fdR)) / np.max(np.abs(fdR)), np.max(np.abs(gZ - fdZ)) / np.max(np.abs(fdR)),
              np.max(np.abs(cR - fcR)) / np.max(np.abs(fcZ)), np.max(np.abs(cP - fcP)) / np.max(np.abs(fcZ)),
              np.max(np.abs(cZ - fcZ)) / np.max(np.abs(fcZ)))
    return float(err)


def q_field_line(f, psiN0, nturns=3):
    R0s = float(f.outboard_R(psiN0)[0]); Z0s = f.Z_axis

    def rhs(phi, y):
        BR, Bp, BZ = f.B_cyl(np.array([y[0]]), np.array([y[1]]))
        return [y[0] * BR[0] / Bp[0], y[0] * BZ[0] / Bp[0]]

    def ev(phi, y):
        return y[1] - f.Z_axis
    BZ0 = f.B_cyl(np.array([R0s]), np.array([Z0s]))[2][0]
    ev.direction = 1.0 if BZ0 > 0 else -1.0
    sol = solve_ivp(rhs, (0, 2 * np.pi * 8 * nturns), [R0s, Z0s], events=ev,
                    rtol=1e-10, atol=1e-11, method="DOP853")
    ph = sol.t_events[0]; yR = sol.y_events[0][:, 0]
    keep = (yR > f.R_axis) & (ph > 1e-6)
    ph = ph[keep]
    q = ph[nturns - 1] / (2 * np.pi * nturns)
    end = sol.y_events[0][keep][nturns - 1]
    drift = abs(float(f.psiN(end[0], end[1])) - psiN0)
    return float(q), float(drift)


if __name__ == "__main__":
    res = {}
    for tag in ("pos", "neg"):
        f = ShapedField(os.path.join(OUT, f"eq_{tag}.npz"))
        r = dict(divB=divB_check(f), gc_terms_fd_rel_err=gc_terms_check(f))
        xs = [0.0025, 0.01, 0.04, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95]
        qt = [q_field_line(f, x) for x in xs]
        xq, qm2 = f.d["xq"], f.d["q"]
        r["q_trace"] = dict(psiN=xs, q_fieldline=[a for a, b in qt], psiN_drift=[b for a, b in qt],
                            q_m2_contour=[float(np.interp(x, xq, qm2)) if x >= xq[0] else None for x in xs])
        # q0: quadratic extrapolation of traced q(psiN) from the three innermost surfaces
        c = np.polyfit(xs[:3], [a for a, b in qt[:3]], 2)
        r["q0_fieldline_extrap"] = float(c[-1])
        r["q0_m2"] = f.q0_m2
        r["q95_fieldline"] = qt[-1][0]
        r["q95_m2"] = f.q95_m2
        res[tag] = r
        print(tag, json.dumps(r, indent=1), flush=True)
    json.dump(res, open(os.path.join(OUT, "validation.json"), "w"), indent=1)
