"""mhd_local.py : flux-surface quantities, Mercier criterion and s-alpha parameters for a
Module 2 Grad-Shafranov equilibrium.

Conventions (Module 2): B = grad(psi) x grad(phi) + F grad(phi); psi maximal on the axis,
psi = 0 on the boundary; psiN = x = 1 - psi/psi_axis. u = psi_axis * x (increases outward).
Toroidal flux label psi_t = Phi_tor / (2 pi) with d psi_t = q du.

Mercier criterion in the form of Bauer, Betancourt and Garabedian (1984) as written by
Landreman and Jorge (2020, J. Plasma Phys. 86, 905860510, eqs. 4.16-4.20):
    D_Merc = D_shear + D_curr + D_well + D_geod  > 0 for stability,
    D_shear = (d iota/d psi_t)^2 / (16 pi^2)
    D_curr  = -(1/(2pi)^4) (d iota/d psi_t) Int dS (Xi.B)/|grad psi_t|^3,  Xi = mu0 J - I' B
    D_well  = mu0 p'/(2pi)^6 [V'' - mu0 p' Int dS/(B^2 |grad psi_t|)] Int dS B^2/|grad psi_t|^3
    D_geod  = (1/(2pi)^6) { [Int dS mu0 J.B/|grad psi_t|^3]^2
                            - Int dS B^2/|grad psi_t|^3 * Int dS (mu0 J.B)^2/(B^2 |grad psi_t|^3) }
with ' = d/d psi_t, I = (1/2pi) * contour integral of B_pol dl (covariant poloidal component).
(Signs s_G = s_psi = +1 for this orientation; checked against the Suydam limit in validate.py.)
We report the normalized index  D_M = D_Merc / (4 D_shear)  ( = -D_I of Glasser, Greene and
Johnson 1975), which reduces in a cylinder to the Suydam (1958) form
    D_S = 1/4 + 2 mu0 (dp/dr) q^2 / (r B^2 (dq/dr)^2),
so D_M = 1/4 for a pressureless plasma and D_M < 0 means Mercier (interchange) unstable.
"""
import numpy as np
from scipy.interpolate import CubicSpline

MU0 = 4e-7 * np.pi


class EqView:
    """Minimal interface: ev(R,Z,dR,dZ) psi spline, psi_axis, R_axis, Z_axis,
    F(x), Fx(x), p(x), px(x), ray_radius(theta) of the plasma boundary seen from the axis."""


def from_solver(eq, profiles):
    v = EqView()
    v.ev = eq.ev
    v.psi_axis, v.R_axis, v.Z_axis = float(eq.psi_axis), eq.R_axis, eq.Z_axis
    a_p, c_F = eq.meta["a_p"], eq.meta["c_F"]
    pa = v.psi_axis
    v.F = lambda x: eq.F_func(np.clip(x, 0, 1))
    v.Fx = lambda x: -MU0 * c_F * pa * profiles.fF(np.clip(x, 0, 1)) / eq.F_func(np.clip(x, 0, 1))
    v.p = lambda x: eq.p_func(np.clip(x, 0, 1))
    v.px = lambda x: -a_p * pa * profiles.fp(np.clip(x, 0, 1))
    v.ray_radius = lambda th: eq.op.boundary.ray_radius(th, eq.R_axis, eq.Z_axis)
    v.eq = eq
    return v


def from_field(fld):
    """From the Module 3 ShapedField (npz of a Module 2 solution). No pressure stored: q only."""
    v = EqView()
    v.ev = lambda R, Z, dR=0, dZ=0: fld.sp.ev(R, Z, dx=dR, dy=dZ)
    v.psi_axis, v.R_axis, v.Z_axis = fld.psi_axis, fld.R_axis, fld.Z_axis
    v.F = lambda x: fld.Fs(np.clip(x, 0, 1))
    v.Fx = lambda x: fld.dFs(np.clip(x, 0, 1))
    v.p = v.px = None
    thb = np.arctan2(fld.Zb - fld.Z_axis, fld.Rb - fld.R_axis)
    rb = np.hypot(fld.Rb - fld.R_axis, fld.Zb - fld.Z_axis)
    o = np.argsort(thb)
    v.ray_radius = lambda th: np.interp(np.mod(th + np.pi, 2 * np.pi) - np.pi, thb[o], rb[o], period=2 * np.pi)
    return v


def trace(v, x, ntheta=512):
    x = np.atleast_1d(np.asarray(x, float))
    th = np.linspace(0, 2 * np.pi, ntheta, endpoint=False)
    rb = v.ray_radius(th)
    TH = np.broadcast_to(th, (x.size, ntheta))
    X = np.broadcast_to(x[:, None], (x.size, ntheta))
    c, s = np.cos(TH), np.sin(TH)
    lo, hi = np.zeros(X.shape), 1.05 * np.broadcast_to(rb, X.shape)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f = 1.0 - v.ev(v.R_axis + mid * c, v.Z_axis + mid * s) / v.psi_axis - X
        hi = np.where(f > 0, mid, hi)
        lo = np.where(f > 0, lo, mid)
    r = 0.5 * (lo + hi)
    return TH, r, v.R_axis + r * c, v.Z_axis + r * s


def surface_q(v, x, ntheta=512):
    TH, r, R, Z = trace(v, x, ntheta)
    gR, gZ = v.ev(R, Z, 1, 0), v.ev(R, Z, 0, 1)
    dpsidr = gR * np.cos(TH) + gZ * np.sin(TH)
    w = r / np.abs(dpsidr)
    return v.F(x) * (w / R).mean(axis=1)


def profiles(v, x, ntheta=512, R0=6.2, B0=5.3):
    """All flux-surface quantities on the grid x (psiN). Returns dict of arrays."""
    x = np.asarray(x, float)
    TH, r, R, Z = trace(v, x, ntheta)
    dth = 2 * np.pi / ntheta
    gR, gZ = v.ev(R, Z, 1, 0), v.ev(R, Z, 0, 1)
    gpsi = np.hypot(gR, gZ)
    dpsidr = gR * np.cos(TH) + gZ * np.sin(TH)
    w = r / np.abs(dpsidr)                # dl/|grad psi| per unit theta
    dl = gpsi * w                          # dl per unit theta
    pa = v.psi_axis
    F, Fx, p, px = v.F(x), v.Fx(x), v.p(x), v.px(x)
    F_psi, p_psi = -Fx / pa, -px / pa      # d/dpsi
    Fc, Fpc, ppc = F[:, None], F_psi[:, None], p_psi[:, None]
    Bp = gpsi / R
    B2 = Bp ** 2 + (Fc / R) ** 2
    muJB = MU0 * Fc * ppc + B2 * Fpc       # mu0 J.B
    q = F * (w / R).sum(axis=1) * dth / (2 * np.pi)
    dVdu = 2 * np.pi * (R * w).sum(axis=1) * dth
    I = (Bp * dl).sum(axis=1) * dth / (2 * np.pi)
    qc = q[:, None]
    gt = qc * gpsi                          # |grad psi_t|
    dS = 2 * np.pi * R * dl * dth           # area element (sum over theta)
    A1 = (dS * B2 / gt ** 3).sum(axis=1)
    A2 = (dS * muJB / gt ** 3).sum(axis=1)
    A3 = (dS * muJB ** 2 / (B2 * gt ** 3)).sum(axis=1)
    A4 = (dS / (B2 * gt)).sum(axis=1)
    JB_avg = (dS / gpsi * muJB).sum(axis=1) / (dS / gpsi).sum(axis=1) / MU0   # <J.B>
    # derivatives along x (psiN); d/dpsi_t = 1/(q pa) d/dx
    cs = lambda y: CubicSpline(x, y)
    qx = cs(q)(x, 1)
    dVt = dVdu / q
    Vtt = cs(dVt)(x, 1) / (q * pa)
    Ix = cs(I)(x, 1)
    iota_t = -qx / q ** 2 / (q * pa)
    p_t = px / (q * pa)
    Ip_t = Ix / (q * pa)
    tp = (2 * np.pi)
    D_shear = iota_t ** 2 / (16 * np.pi ** 2)
    D_curr = -iota_t * (A2 - Ip_t * A1) / tp ** 4
    D_well = MU0 * p_t * (Vtt - MU0 * p_t * A4) * A1 / tp ** 6
    D_geod = (A2 ** 2 - A1 * A3) / tp ** 6
    D_merc = D_shear + D_curr + D_well + D_geod
    # midplane half-width r (outboard + inboard ray, Z_axis plane), s and alpha
    th = TH[0]
    i0, ipi = 0, np.argmin(np.abs(th - np.pi))
    rmid = 0.5 * (r[:, i0] + r[:, ipi])
    rx = cs(rmid)(x, 1)
    s = rmid / q * qx / rx
    alpha = -2 * MU0 * R0 * q ** 2 * (px / rx) / B0 ** 2
    dpdr, dqdr = px / rx, qx / rx
    D_suydam = 0.25 + 2 * MU0 * dpdr * q ** 2 / (rmid * B0 ** 2 * dqdr ** 2)
    D_mercier_circ = 0.25 + 2 * MU0 * dpdr * q ** 2 * (1 - q ** 2) / (rmid * B0 ** 2 * dqdr ** 2)
    # sensitivity: volume-equivalent minor radius r_eq = sqrt(V / (2 pi^2 R0))
    V = np.concatenate([[0.0], np.cumsum(0.5 * (dVdu[1:] + dVdu[:-1]) * np.diff(x) * pa)])
    V += 0.5 * dVdu[0] * x[0] * pa       # small piece from the axis to the first surface (approx)
    req = np.sqrt(V / (2 * np.pi ** 2 * R0))
    reqx = dVdu * pa / (4 * np.pi ** 2 * R0 * req)
    s_eq = req / q * qx / reqx
    alpha_eq = -2 * MU0 * R0 * q ** 2 * (px / reqx) / B0 ** 2
    return dict(x=x, q=q, qx=qx, r=rmid, s=s, alpha=alpha, r_eq=req, s_eq=s_eq, alpha_eq=alpha_eq, p=p, dpdr=dpdr, dqdr=dqdr,
                I=I, dVdu=dVdu, Vtt=Vtt, JB_avg=JB_avg,
                D_shear=D_shear, D_curr=D_curr, D_well=D_well, D_geod=D_geod, D_merc=D_merc,
                DM=D_merc / (4 * D_shear), D_suydam=D_suydam, D_mercier_circ=D_mercier_circ)
