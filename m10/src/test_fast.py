import sys, time, numpy as np
sys.path.insert(0, '.')
from alphas import load, M, Q, V_ALPHA
from orbits import gc_rhs
import fastfield as ff
for mach in ('sparc', 'iter'):
    f = load(mach)
    prm, sp, geo = ff.pack(f, 0.0)
    print(mach, 'R_out', prm[4], 'F_edge', prm[1], 'R_axis', f.R_axis)
    rng = np.random.default_rng(0)
    R = rng.uniform(f.Rb.min(), f.Rb.max(), 200); Z = rng.uniform(f.Zb.min()*.8, f.Zb.max()*.8, 200)
    d = np.empty(6); err = 0; ws = ff.scratch()
    for i in range(200):
        ff.psi_derivs(sp[0], sp[1], sp[2], sp[3], R[i], Z[i], d, ws)
        ref = [f.sp.ev(R[i], Z[i]), f.sp.ev(R[i], Z[i], dx=1), f.sp.ev(R[i], Z[i], dy=1),
               f.sp.ev(R[i], Z[i], dx=2), f.sp.ev(R[i], Z[i], dx=1, dy=1), f.sp.ev(R[i], Z[i], dy=2)]
        err = max(err, max(abs(d[k]-ref[k])/(abs(ref[k])+1e-3*abs(f.psi_axis)) for k in range(6)))
    print(' spline max rel err', err)
    # GC rhs vs python, delta 0
    lam = rng.uniform(-1, 1, 200); vpar = lam*V_ALPHA
    mu = M*(V_ALPHA**2-vpar**2)/(2*f.Bmag(R, Z))
    ref = np.array(gc_rhs(f, R, Z, vpar, mu, M, Q))
    out = np.empty(4); e = 0
    for i in range(200):
        ff.gc_rhs3(prm, sp, R[i], 0.3, Z[i], vpar[i], mu[i], M, Q, out, np.empty(3), np.empty((3,3)), ws)
        e = max(e, np.max(np.abs(out - ref[:, i]) / (np.abs(ref[:, i]) + 1e-6*np.abs(ref[:, i]).max())))
    print(' gc rhs max rel diff vs Module 3 gc_rhs', e)
    # div B with ripple, finite differences
    prm1 = prm.copy(); prm1[2] = 0.01
    B = np.empty(3); J = np.empty((3, 3)); h = 1e-5; dmax = 0; Bs = 0
    for i in range(200):
        ph = rng.uniform(0, 2*np.pi)
        def Bv(r, p, z):
            ff.field_jac(prm1, sp, r, p, z, B, J, ws); return B.copy()
        dRB = ((R[i]+h)*Bv(R[i]+h, ph, Z[i])[0]-(R[i]-h)*Bv(R[i]-h, ph, Z[i])[0])/(2*h)/R[i]
        dP = (Bv(R[i], ph+h, Z[i])[1]-Bv(R[i], ph-h, Z[i])[1])/(2*h)/R[i]
        dZ = (Bv(R[i], ph, Z[i]+h)[2]-Bv(R[i], ph, Z[i]-h)[2])/(2*h)
        Bv(R[i], ph, Z[i])
        dmax = max(dmax, abs(dRB+dP+dZ)/ (np.linalg.norm(J)))
    print(' divB/|grad B| max (FD, delta0=1%)', dmax)
