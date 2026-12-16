"""
gs_solver.py : a from-scratch fixed-boundary Grad-Shafranov equilibrium solver.

Author: Manav S. Thompson (fusion physics portfolio, Module 2)

Physics conventions
-------------------
* psi is the poloidal flux per radian (psi = R * A_phi). Then
      B_pol = grad(psi) x grad(phi),   |B_pol| = |grad psi| / R,
      B_tor = F(psi) / R.
* The Grad-Shafranov (GS) equation is
      Delta* psi = R d/dR( (1/R) dpsi/dR ) + d^2psi/dZ^2 = -mu0 R J_phi,
      J_phi      = R p'(psi) + F F'(psi) / (mu0 R).
* psi = 0 on the plasma boundary. For positive plasma current psi has a
  maximum psi_axis > 0 on the magnetic axis. The normalised flux is
      psiN = (psi - psi_axis) / (psi_b - psi_axis) = 1 - psi / psi_axis,
  so psiN = 0 on the axis and psiN = 1 on the boundary.

Numerical method
----------------
* Rectangular (R, Z) grid. Nodes strictly inside the boundary are unknowns.
* The curved boundary is handled with the Shortley-Weller method: when a grid
  neighbour lies outside, the stencil arm is shortened to end exactly on the
  boundary, where psi = 0. This keeps the scheme second order globally
  (a plain staircase mask would only be first order).
* The R part of Delta* uses the conservative form R d/dR((1/R) dpsi/dR).
* The sparse matrix is factorised once with SuperLU (scipy.sparse.linalg.splu)
  and reused for every Picard iteration, because for a fixed boundary only the
  right-hand side changes.
* Nonlinear profiles: p'(psi) and FF'(psi) are polynomials in psiN. Their two
  amplitudes are fixed every iteration by a target plasma current Ip and a
  target poloidal beta betap (Picard iteration with under-relaxation).
* Diagnostics need psi slightly outside the boundary (so interpolation near the
  edge is smooth). psi is extended a few cells outward with local least-squares
  cubic fits that use interior values plus psi = 0 on the boundary, then a
  bicubic spline is built on the whole grid.
"""

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy import ndimage
from scipy.interpolate import RectBivariateSpline
from scipy.spatial import cKDTree

MU0 = 4e-7 * np.pi


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------
def bisect_vec(f, lo, hi, n=60):
    """Vectorised bisection. Assumes f(lo) < 0 <= f(hi) elementwise."""
    lo = np.array(lo, dtype=float)
    hi = np.array(hi, dtype=float)
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        neg = f(mid) < 0
        lo = np.where(neg, mid, lo)
        hi = np.where(neg, hi, mid)
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Plasma boundaries. Every boundary provides a level-set function phi(R, Z)
# that is negative inside and zero on the boundary, a bounding box, and an
# interior reference point used for ray casting.
# ---------------------------------------------------------------------------
class Boundary:
    Rc = 0.0
    Zc = 0.0

    def phi(self, R, Z):
        raise NotImplementedError

    def bbox(self):
        raise NotImplementedError

    def ray_radius(self, theta, Rc=None, Zc=None):
        """Distance from (Rc, Zc) to the boundary along direction theta."""
        Rc = self.Rc if Rc is None else Rc
        Zc = self.Zc if Zc is None else Zc
        theta = np.asarray(theta, dtype=float)
        Rmin, Rmax, Zmin, Zmax = self.bbox()
        rmax = 1.5 * np.hypot(Rmax - Rmin, Zmax - Zmin)
        c, s = np.cos(theta), np.sin(theta)
        f = lambda r: self.phi(Rc + r * c, Zc + r * s)
        return bisect_vec(f, np.zeros_like(theta), np.full_like(theta, rmax), n=64)

    def curve(self, n=1024):
        th = np.linspace(0, 2 * np.pi, n, endpoint=False)
        r = self.ray_radius(th)
        return self.Rc + r * np.cos(th), self.Zc + r * np.sin(th)

    def perimeter(self, n=4096):
        R, Z = self.curve(n)
        return np.sum(np.hypot(np.diff(np.r_[R, R[0]]), np.diff(np.r_[Z, Z[0]])))

    def area(self, n=4096):
        R, Z = self.curve(n)
        return 0.5 * abs(np.sum(R * np.roll(Z, -1) - np.roll(R, -1) * Z))

    def shape(self, n=8192):
        """Geometric R0, a, elongation and triangularity measured from the curve."""
        R, Z = self.curve(n)
        Rmax, Rmin = R.max(), R.min()
        a = 0.5 * (Rmax - Rmin)
        Rg = 0.5 * (Rmax + Rmin)
        kappa = (Z.max() - Z.min()) / (2 * a)
        du = (Rg - R[np.argmax(Z)]) / a
        dl = (Rg - R[np.argmin(Z)]) / a
        return dict(R0=Rg, a=a, kappa=kappa, delta=0.5 * (du + dl))


class MillerBoundary(Boundary):
    """R = R0 + a cos(theta + arcsin(delta) sin theta),  Z = kappa a sin theta."""

    def __init__(self, R0, a, kappa, delta):
        self.R0, self.a, self.kappa, self.delta = float(R0), float(a), float(kappa), float(delta)
        self.alpha = np.arcsin(self.delta)
        self.Rc, self.Zc = self.R0, 0.0

    def curve_param(self, n=1024):
        th = np.linspace(0, 2 * np.pi, n, endpoint=False)
        R = self.R0 + self.a * np.cos(th + self.alpha * np.sin(th))
        Z = self.kappa * self.a * np.sin(th)
        return R, Z

    def bbox(self):
        ka = self.kappa * self.a
        return self.R0 - self.a, self.R0 + self.a, -ka, ka

    def phi(self, R, Z):
        # For a given Z the Miller curve has exactly one outboard point
        # (theta in [-pi/2, pi/2]) and one inboard point, so inside-ness is
        # R_in(Z) < R < R_out(Z) with |Z| < kappa a. phi is zero on the curve.
        R = np.asarray(R, dtype=float)
        Z = np.asarray(Z, dtype=float)
        ka = self.kappa * self.a
        s = np.clip(Z / ka, -1.0, 1.0)
        t1 = np.arcsin(s)
        t2 = np.pi - t1
        Rout = self.R0 + self.a * np.cos(t1 + self.alpha * np.sin(t1))
        Rin = self.R0 + self.a * np.cos(t2 + self.alpha * np.sin(t2))
        return np.maximum(Rin - R, R - Rout) + np.maximum(0.0, np.abs(Z) - ka)


class LevelSetBoundary(Boundary):
    """Boundary given as the zero contour of a function (negative inside),
    restricted to a bounding box so that only one closed region counts."""

    def __init__(self, func, bbox, center, pad=0.02):
        self.func = func
        self._bbox = bbox
        self.Rc, self.Zc = center
        Rmin, Rmax, Zmin, Zmax = bbox
        dR, dZ = Rmax - Rmin, Zmax - Zmin
        self._box = (Rmin - pad * dR, Rmax + pad * dR, Zmin - pad * dZ, Zmax + pad * dZ)

    def bbox(self):
        return self._bbox

    def phi(self, R, Z):
        R = np.asarray(R, dtype=float)
        Z = np.asarray(Z, dtype=float)
        b = self._box
        inbox = (R > b[0]) & (R < b[1]) & (Z > b[2]) & (Z < b[3])
        val = np.where(inbox, self.func(np.where(inbox, R, self.Rc), np.where(inbox, Z, self.Zc)), 1.0)
        return np.where(inbox, val, 1.0)


# ---------------------------------------------------------------------------
# Grid and the discrete Delta* operator
# ---------------------------------------------------------------------------
class Grid:
    """Uniform rectangular grid covering the boundary's bounding box plus a margin."""

    def __init__(self, boundary, nR, margin=9):
        Rmin, Rmax, Zmin, Zmax = boundary.bbox()
        self.hR = (Rmax - Rmin) / (nR - 1 - 2 * margin)
        self.R = Rmin - margin * self.hR + self.hR * np.arange(nR)
        nZ = int(round((Zmax - Zmin) / self.hR)) + 1 + 2 * margin
        self.hZ = (Zmax - Zmin) / (nZ - 1 - 2 * margin)
        self.Z = Zmin - margin * self.hZ + self.hZ * np.arange(nZ)
        self.nR, self.nZ = nR, nZ
        self.RR, self.ZZ = np.meshgrid(self.R, self.Z, indexing="ij")


class GSOperator:
    """Shortley-Weller discretisation of Delta* on the nodes inside the boundary."""

    def __init__(self, boundary, nR, margin=9, nsub=8):
        self.boundary = boundary
        g = self.grid = Grid(boundary, nR, margin)
        phi = boundary.phi(g.RR, g.ZZ)
        self.inside = inside = phi < 0
        self.n = int(inside.sum())
        self.idx = -np.ones(inside.shape, dtype=np.int64)
        self.idx[inside] = np.arange(self.n)
        I, J = np.nonzero(inside)
        self.I, self.J = I, J
        Rp, Zp = g.R[I], g.Z[J]
        self.Rin = Rp

        # arm lengths in the four directions (full h, or cut at the boundary)
        arms = {}
        for name, di, dj, h in (("E", 1, 0, g.hR), ("W", -1, 0, g.hR),
                                ("N", 0, 1, g.hZ), ("S", 0, -1, g.hZ)):
            nb_in = inside[I + di, J + dj]
            d = np.full(self.n, h)
            cut = ~nb_in
            if cut.any():
                R0c, Z0c = Rp[cut], Zp[cut]
                f = lambda t, R0c=R0c, Z0c=Z0c, di=di, dj=dj: boundary.phi(R0c + di * t * g.hR,
                                                                              Z0c + dj * t * g.hZ)
                t = bisect_vec(f, np.zeros(cut.sum()), np.ones(cut.sum()), n=60)
                d[cut] = np.maximum(t, 1e-8) * h
            arms[name] = (d, nb_in, di, dj)
        self.arms = arms
        dE, dW, dN, dS = arms["E"][0], arms["W"][0], arms["N"][0], arms["S"][0]
        cR = 2.0 * Rp / (dE + dW)
        aE = cR / (dE * (Rp + 0.5 * dE))
        aW = cR / (dW * (Rp - 0.5 * dW))
        cZ = 2.0 / (dN + dS)
        aN = cZ / dN
        aS = cZ / dS

        rows = [np.arange(self.n)]
        cols = [np.arange(self.n)]
        vals = [-(aE + aW + aN + aS)]
        for name, coef in (("E", aE), ("W", aW), ("N", aN), ("S", aS)):
            d, nb_in, di, dj = arms[name]
            m = nb_in
            rows.append(np.nonzero(m)[0])
            cols.append(self.idx[I[m] + di, J[m] + dj])
            vals.append(coef[m])
        self.L = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                               shape=(self.n, self.n))
        self.lu = spla.splu(self.L)

        # area fraction of each node's cell that lies inside the plasma
        self.frac = cell_fractions(g, boundary, inside, nsub)
        self.w = self.frac * g.hR * g.hZ          # area weight per node (m^2)
        self.wmask = self.frac > 0

    def solve(self, rhs_inside):
        """Solve Delta* psi = rhs on inside nodes with psi = 0 on the boundary.
        Returns psi on the full grid (zero outside)."""
        psi = np.zeros(self.inside.shape)
        psi[self.inside] = self.lu.solve(np.asarray(rhs_inside, dtype=float))
        return psi

    def apply(self, psi_grid):
        """Apply the discrete operator to a full-grid psi (only inside values used)."""
        return self.L @ psi_grid[self.inside]


def cell_fractions(g, boundary, inside, nsub=8):
    """Fraction of each node's control cell [R +- hR/2] x [Z +- hZ/2] inside the boundary,
    estimated by sub-sampling cells in the boundary band."""
    frac = inside.astype(float)
    st = np.ones((3, 3), bool)
    band = ndimage.binary_dilation(inside, st) & ndimage.binary_dilation(~inside, st)
    I, J = np.nonzero(band)
    off = ((np.arange(nsub) + 0.5) / nsub - 0.5)
    oR, oZ = np.meshgrid(off * g.hR, off * g.hZ, indexing="ij")
    Rs = g.R[I][:, None] + oR.ravel()[None, :]
    Zs = g.Z[J][:, None] + oZ.ravel()[None, :]
    frac[I, J] = (boundary.phi(Rs, Zs) < 0).mean(axis=1)
    return frac


# ---------------------------------------------------------------------------
# Extending psi outside the boundary (for smooth interpolation near the edge)
# ---------------------------------------------------------------------------
def extend_psi(op, psi, nlayers=6, k_in=40, k_b=14):
    g = op.grid
    inside = op.inside
    st = np.ones((3, 3), bool)
    ext = ndimage.binary_dilation(inside, st, iterations=nlayers) & ~inside
    out = psi.copy()

    # boundary samples (psi = 0) at about half a cell spacing
    per = op.boundary.perimeter()
    nb = int(per / (0.5 * min(g.hR, g.hZ))) + 64
    Rb, Zb = op.boundary.curve(nb)

    uin = np.column_stack([g.RR[inside] / g.hR, g.ZZ[inside] / g.hZ])
    ub = np.column_stack([Rb / g.hR, Zb / g.hZ])
    vin = psi[inside]
    tin, tb = cKDTree(uin), cKDTree(ub)

    Ie, Je = np.nonzero(ext)
    ut = np.column_stack([g.R[Ie] / g.hR, g.Z[Je] / g.hZ])
    _, iin = tin.query(ut, k=k_in)
    _, ib = tb.query(ut, k=k_b)
    P = np.concatenate([uin[iin], ub[ib]], axis=1) - ut[:, None, :]      # (m, k, 2)
    V = np.concatenate([vin[iin], np.zeros(ib.shape)], axis=1)          # (m, k)
    x, y = P[..., 0], P[..., 1]
    A = np.stack([np.ones_like(x), x, y, x * x, x * y, y * y,
                  x ** 3, x * x * y, x * y * y, y ** 3], axis=-1)         # (m, k, 10)
    coef = np.einsum("mij,mj->mi", np.linalg.pinv(A), V)
    out[Ie, Je] = coef[:, 0]

    # remaining far-away nodes: smooth harmonic fill (only to avoid kinks in the spline)
    known = inside | ext
    far = ~known
    if far.any():
        nf = int(far.sum())
        fidx = -np.ones(far.shape, dtype=np.int64)
        fidx[far] = np.arange(nf)
        If, Jf = np.nonzero(far)
        rows, cols, vals = [], [], []
        rhs = np.zeros(nf)
        diag = np.zeros(nf)
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ii, jj = If + di, Jf + dj
            ok = (ii >= 0) & (ii < g.nR) & (jj >= 0) & (jj < g.nZ)
            diag[ok] += 1.0
            iic, jjc = np.clip(ii, 0, g.nR - 1), np.clip(jj, 0, g.nZ - 1)
            nb_far = ok & far[iic, jjc]
            nb_known = ok & ~far[iic, jjc]
            rows.append(np.nonzero(nb_far)[0])
            cols.append(fidx[iic[nb_far], jjc[nb_far]])
            vals.append(-np.ones(nb_far.sum()))
            rhs[nb_known] += out[iic[nb_known], jjc[nb_known]]
        rows.append(np.arange(nf))
        cols.append(np.arange(nf))
        vals.append(diag)
        M = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nf, nf))
        out[far] = spla.spsolve(M, rhs)
    return out


# ---------------------------------------------------------------------------
# Field evaluators: spline of a gridded psi, or an analytic function
# ---------------------------------------------------------------------------
class SplinePsi:
    def __init__(self, R, Z, psi_full):
        self.s = RectBivariateSpline(R, Z, psi_full, kx=3, ky=3, s=0)

    def __call__(self, R, Z, dR=0, dZ=0):
        return self.s.ev(R, Z, dx=dR, dy=dZ)


# ---------------------------------------------------------------------------
# Profiles for the nonlinear solver
# ---------------------------------------------------------------------------
class PolyProfiles:
    """p'(psi) = a_p * fp(psiN),  FF'(psi) = mu0 * c_F * fF(psiN),
    with fp, fF polynomials in psiN (numpy coefficient order: c0 + c1 x + ...).
    The amplitudes a_p and c_F are set during the solve by Ip and betap."""

    def __init__(self, fp_coef, fF_coef):
        P = np.polynomial.Polynomial
        self.fp = P(fp_coef)
        self.fF = P(fF_coef)
        Ip_, IF_ = self.fp.integ(), self.fF.integ()
        self.Gp = lambda x: Ip_(1.0) - Ip_(x)     # int_x^1 fp
        self.GF = lambda x: IF_(1.0) - IF_(x)     # int_x^1 fF

    @staticmethod
    def power(m, n):
        """Coefficients of (1 - x^m)^n for integers m, n (a polynomial)."""
        P = np.polynomial.Polynomial
        base = P([1.0] + [0.0] * (m - 1) + [-1.0])
        return (base ** n).coef


def quad_axis(psi, inside, R, Z):
    """Sub-grid maximum of psi from a 3x3 quadratic fit around the largest node."""
    pm = np.where(inside, psi, -np.inf)
    i, j = np.unravel_index(np.argmax(pm), psi.shape)
    hR, hZ = R[1] - R[0], Z[1] - Z[0]
    X, Y = np.meshgrid([-1, 0, 1], [-1, 0, 1], indexing="ij")
    A = np.column_stack([np.ones(9), X.ravel(), Y.ravel(), X.ravel() ** 2, (X * Y).ravel(), Y.ravel() ** 2])
    c = np.linalg.lstsq(A, psi[i - 1:i + 2, j - 1:j + 2].ravel(), rcond=None)[0]
    H = np.array([[2 * c[3], c[4]], [c[4], 2 * c[5]]])
    d = np.linalg.solve(H, -c[1:3])
    d = np.clip(d, -1, 1)
    val = c[0] + c[1] * d[0] + c[2] * d[1] + c[3] * d[0] ** 2 + c[4] * d[0] * d[1] + c[5] * d[1] ** 2
    return val, R[i] + d[0] * hR, Z[j] + d[1] * hZ


# ---------------------------------------------------------------------------
# Equilibrium container + diagnostics
# ---------------------------------------------------------------------------
class Equilibrium:
    """Holds a solved equilibrium and computes diagnostics.

    p_func(psiN) -> pressure [Pa]; F_func(psiN) -> F = R B_tor [T m];
    J_func(R, psiN) -> toroidal current density [A/m^2] (used for Ip).
    """

    def __init__(self, op, psi_full, evaluator, psi_axis, p_func, F_func, J_func,
                 Ip_target, B0, R0, a, meta=None):
        self.op, self.g = op, op.grid
        self.psi_full = psi_full
        self.ev = evaluator
        self.psi_axis = psi_axis
        self.p_func, self.F_func, self.J_func = p_func, F_func, J_func
        self.Ip_target, self.B0, self.R0, self.a = Ip_target, B0, R0, a
        self.meta = meta or {}
        self.find_axis()

    # ----- magnetic axis -------------------------------------------------
    def find_axis(self):
        _, Ra, Za = quad_axis(self.psi_full, self.op.inside, self.g.R, self.g.Z)
        for _ in range(30):
            gR, gZ = self.ev(Ra, Za, 1, 0), self.ev(Ra, Za, 0, 1)
            H = np.array([[self.ev(Ra, Za, 2, 0), self.ev(Ra, Za, 1, 1)],
                          [self.ev(Ra, Za, 1, 1), self.ev(Ra, Za, 0, 2)]])
            step = np.linalg.solve(H, -np.array([gR, gZ]))
            Ra, Za = Ra + step[0], Za + step[1]
            if np.hypot(*step) < 1e-12:
                break
        self.R_axis, self.Z_axis = float(Ra), float(Za)
        self.psi_axis_interp = float(self.ev(Ra, Za))
        self.hess_axis = H

    def psiN(self, R, Z):
        return 1.0 - self.ev(R, Z) / self.psi_axis

    # ----- flux-surface tracing ------------------------------------------
    def trace(self, psiN_targets, ntheta=512):
        """Rays from the magnetic axis. Returns theta, r, R, Z with shape (ns, ntheta)."""
        x = np.atleast_1d(np.asarray(psiN_targets, dtype=float))
        th = np.linspace(0, 2 * np.pi, ntheta, endpoint=False)
        rb = self.op.boundary.ray_radius(th, self.R_axis, self.Z_axis)
        TH = np.broadcast_to(th, (x.size, ntheta))
        RB = np.broadcast_to(rb, (x.size, ntheta))
        X = np.broadcast_to(x[:, None], (x.size, ntheta))
        c, s = np.cos(TH), np.sin(TH)
        f = lambda r: self.psiN(self.R_axis + r * c, self.Z_axis + r * s) - X
        r = bisect_vec(f, np.zeros(X.shape), 1.05 * RB, n=55)
        r = np.where(X >= 1.0, RB, r)      # psiN = 1 is the prescribed boundary itself
        return TH, r, self.R_axis + r * c, self.Z_axis + r * s

    def q_profile(self, psiN_targets, ntheta=512):
        """q(psi) = F/(2 pi) * contour integral of dl / (R |grad psi|).
        Along a ray from the axis, dl/|grad psi| on a surface equals r dtheta / |dpsi/dr|
        (both measure the area between neighbouring surfaces), so
            q = F/(2 pi) * integral_0^{2pi} r / (R |dpsi/dr|) dtheta,
        evaluated with the periodic trapezoid rule (spectrally accurate)."""
        x = np.atleast_1d(np.asarray(psiN_targets, dtype=float))
        TH, r, R, Z = self.trace(x, ntheta)
        dpsidr = self.ev(R, Z, 1, 0) * np.cos(TH) + self.ev(R, Z, 0, 1) * np.sin(TH)
        integ = r / (R * np.abs(dpsidr))
        F = self.F_func(np.clip(x, 0, 1))
        return F * integ.mean(axis=1)

    def q_axis(self):
        """q0 = F_axis / (R_axis sqrt(det Hessian(psi))) from the local elliptic surfaces."""
        H = self.hess_axis
        return float(self.F_func(0.0) / (self.R_axis * np.sqrt(np.linalg.det(H))))

    def surface_shape(self, psiN, ntheta=4096):
        TH, r, R, Z = self.trace([psiN], ntheta)
        R, Z = R[0], Z[0]
        Rmax, Rmin = R.max(), R.min()
        a_s = 0.5 * (Rmax - Rmin)
        Rg = 0.5 * (Rmax + Rmin)
        kappa = (Z.max() - Z.min()) / (2 * a_s)
        du = (Rg - R[np.argmax(Z)]) / a_s
        dl = (Rg - R[np.argmin(Z)]) / a_s
        return dict(R0=float(Rg), a=float(a_s), kappa=float(kappa), delta=float(0.5 * (du + dl)))

    # ----- global quantities ----------------------------------------------
    def globals(self):
        op, g = self.op, self.g
        m = op.wmask
        R = g.RR[m]
        w = op.w[m]
        psin_nodes = np.clip(1.0 - self.psi_full[m] / self.psi_axis, 0.0, 1.0)
        area = w.sum()
        vol = np.sum(2 * np.pi * R * w)
        p = self.p_func(psin_nodes)
        p_avg = np.sum(2 * np.pi * R * w * p) / vol
        J = self.J_func(R, psin_nodes)
        Ip = np.sum(w * J)
        gR = self.ev(R, g.ZZ[m], 1, 0)
        gZ = self.ev(R, g.ZZ[m], 0, 1)
        Bp2 = (gR ** 2 + gZ ** 2) / R ** 2
        WBp = np.sum(2 * np.pi * R * w * Bp2)
        Lp = op.boundary.perimeter()
        Bpbar = MU0 * self.Ip_target / Lp
        betap = 2 * MU0 * p_avg / Bpbar ** 2
        betat = 2 * MU0 * p_avg / self.B0 ** 2
        betaN = 100 * betat * self.a * self.B0 / (self.Ip_target / 1e6)
        li3 = 2 * WBp / (MU0 ** 2 * self.Ip_target ** 2 * self.R0)
        li1 = (WBp / vol) / Bpbar ** 2

        # Ampere's law check on the boundary: contour integral of B_pol dl = mu0 Ip
        th = np.linspace(0, 2 * np.pi, 2048, endpoint=False)
        rb = op.boundary.ray_radius(th, self.R_axis, self.Z_axis)
        k = np.fft.fftfreq(th.size, d=1.0 / th.size)
        drb = np.real(np.fft.ifft(1j * k * np.fft.fft(rb)))
        Rb = self.R_axis + rb * np.cos(th)
        Zb = self.Z_axis + rb * np.sin(th)
        dl = np.sqrt(rb ** 2 + drb ** 2) * (2 * np.pi / th.size)
        Bp_b = np.hypot(self.ev(Rb, Zb, 1, 0), self.ev(Rb, Zb, 0, 1)) / Rb
        ampere = np.sum(Bp_b * dl) / MU0

        return dict(area_m2=area, volume_m3=vol, p_avg_Pa=p_avg, Ip_A=Ip,
                    R_centroid_m=np.sum(w * R) / area,
                    Ip_ampere_A=ampere, betap=betap, betat=betat, betaN=betaN,
                    li3=li3, li1=li1, perimeter_m=Lp,
                    p0_Pa=float(self.p_func(0.0)))


# ---------------------------------------------------------------------------
# Nonlinear fixed-boundary solver (Picard iteration)
# ---------------------------------------------------------------------------
def solve_equilibrium(boundary, nR, Ip, betap, B0, profiles, R0=None, a=None,
                      relax=0.5, tol=1e-10, maxit=500, op=None, verbose=False):
    """Fixed-boundary GS solve with J_phi = a_p R fp(psiN) + c_F fF(psiN) / R.
    a_p is set so that betap (= 2 mu0 <p> / Bpbar^2, Bpbar = mu0 Ip / L_boundary)
    matches the target, and c_F so that the total current equals Ip."""
    op = op or GSOperator(boundary, nR)
    g = op.grid
    shp = boundary.shape() if (R0 is None or a is None) else None
    R0 = R0 if R0 is not None else shp["R0"]
    a = a if a is not None else shp["a"]

    m = op.wmask
    Rw, w = g.RR[m], op.w[m]
    Rin = op.Rin
    vol = np.sum(2 * np.pi * Rw * w)
    Lp = boundary.perimeter()
    Bpbar = MU0 * Ip / Lp
    area = w.sum()

    J = np.full(op.n, Ip / area)
    psi = op.solve(-MU0 * Rin * J)
    hist = []
    a_p = c_F = 0.0
    for it in range(1, maxit + 1):
        psi_ax, _, _ = quad_axis(psi, op.inside, g.R, g.Z)
        xw = np.clip(1.0 - psi[m] / psi_ax, 0.0, 1.0)
        P1 = np.sum(2 * np.pi * Rw * w * psi_ax * profiles.Gp(xw))   # int p dV per unit a_p
        a_p = betap * Bpbar ** 2 * vol / (2 * MU0 * P1)
        Ip1 = np.sum(w * Rw * profiles.fp(xw))
        IF1 = np.sum(w * profiles.fF(xw) / Rw)
        c_F = (Ip - a_p * Ip1) / IF1
        xin = np.clip(1.0 - psi[op.inside] / psi_ax, 0.0, 1.0)
        J = a_p * Rin * profiles.fp(xin) + c_F * profiles.fF(xin) / Rin
        psi_new = op.solve(-MU0 * Rin * J)
        change = np.max(np.abs(psi_new - psi)) / abs(psi_ax)
        psi = relax * psi_new + (1 - relax) * psi
        hist.append(change)
        if verbose and (it % 10 == 0 or change < tol):
            print(f"  it {it:3d}  change {change:.2e}  psi_ax {psi_ax:.5f}")
        if change < tol:
            break
    psi_ax, _, _ = quad_axis(psi, op.inside, g.R, g.Z)
    F_b = R0 * B0

    def p_func(x, a_p=a_p, psi_ax=psi_ax):
        return a_p * psi_ax * profiles.Gp(np.asarray(x))

    def F_func(x, c_F=c_F, psi_ax=psi_ax):
        return np.sqrt(F_b ** 2 + 2 * MU0 * c_F * psi_ax * profiles.GF(np.asarray(x)))

    def J_func(R, x, a_p=a_p, c_F=c_F):
        return a_p * R * profiles.fp(x) + c_F * profiles.fF(x) / R

    psi_full = extend_psi(op, psi)
    eq = Equilibrium(op, psi_full, SplinePsi(g.R, g.Z, psi_full), psi_ax, p_func, F_func, J_func,
                     Ip, B0, R0, a,
                     meta=dict(iterations=it, final_change=hist[-1], a_p=a_p, c_F=c_F, history=hist))
    return eq


def diagnostics(eq, nq=60):
    """Standard diagnostic set for an equilibrium (dictionary of plain floats)."""
    x = np.linspace(0.02, 1.0, nq)
    q = eq.q_profile(x)
    q95 = float(eq.q_profile([0.95])[0])
    qedge = float(eq.q_profile([1.0])[0])
    q0 = eq.q_axis()
    gl = eq.globals()
    s95 = eq.surface_shape(0.95)
    shp = eq.op.boundary.shape()
    d = dict(q0=q0, q95=q95, q_edge=qedge,
             R_axis_m=eq.R_axis, Z_axis_m=eq.Z_axis,
             shafranov_shift_m=eq.R_axis - shp["R0"],
             shafranov_shift_over_a=(eq.R_axis - shp["R0"]) / shp["a"],
             kappa95=s95["kappa"], delta95=s95["delta"],
             kappa_b=shp["kappa"], delta_b=shp["delta"],
             psi_axis_Wb_per_rad=eq.psi_axis,
             F_axis_Tm=float(eq.F_func(0.0)), F_edge_Tm=float(eq.F_func(1.0)))
    d.update({k: float(v) for k, v in gl.items()})
    # shift measured from the area centroid of the boundary (removes the purely geometric
    # offset that a lopsided shape has even with no plasma pressure or current effects)
    d["shift_from_centroid_m"] = eq.R_axis - gl["R_centroid_m"]
    d["ampere_rel_err"] = (gl["Ip_ampere_A"] - eq.Ip_target) / eq.Ip_target
    d["Ip_rel_err"] = (gl["Ip_A"] - eq.Ip_target) / eq.Ip_target
    return d, x, q


# ---------------------------------------------------------------------------
# Engineering q95 estimate (ITER Physics Basis 1999, Uckan form)
# ---------------------------------------------------------------------------
def q95_engineering(a, R0, B0, Ip_MA, kappa, delta):
    eps = a / R0
    shape = 0.5 * (1 + kappa ** 2 * (1 + 2 * delta ** 2 - 1.2 * delta ** 3))
    corr = (1.17 - 0.65 * eps) / (1 - eps ** 2) ** 2
    return 5 * a ** 2 * B0 / (R0 * Ip_MA) * shape * corr


# ---------------------------------------------------------------------------
# Solov'ev analytic equilibrium: Cerfon and Freidberg, Phys. Plasmas 17, 032502 (2010)
# Normalised: x = R/R0, y = Z/R0, psi = psi0 * Psi(x, y),
#   x d/dx((1/x) dPsi/dx) + d2Psi/dy2 = (1 - A) x^2 + A,
# i.e. mu0 p' = -(1 - A) psi0 / R0^4 and F F' = -A psi0 / R0^2 (both constant).
# Up-down symmetric case: 7 homogeneous polynomials, coefficients from 7 boundary
# conditions that fix the boundary points, the top tangent and three curvatures.
# ---------------------------------------------------------------------------
class CerfonFreidberg:
    def __init__(self, eps, kappa, delta, A):
        self.eps, self.kappa, self.delta, self.A = eps, kappa, delta, A
        al = np.arcsin(delta)
        N1 = -(1 + al) ** 2 / (eps * kappa ** 2)
        N2 = (1 - al) ** 2 / (eps * kappa ** 2)
        N3 = -kappa / (eps * np.cos(al) ** 2)
        xo, xi, xt, yt = 1 + eps, 1 - eps, 1 - delta * eps, kappa * eps
        rows = [
            (lambda d: d(xo, 0.0, "f")),
            (lambda d: d(xi, 0.0, "f")),
            (lambda d: d(xt, yt, "f")),
            (lambda d: d(xt, yt, "x")),
            (lambda d: d(xo, 0.0, "yy") + N1 * d(xo, 0.0, "x")),
            (lambda d: d(xi, 0.0, "yy") + N2 * d(xi, 0.0, "x")),
            (lambda d: d(xt, yt, "xx") + N3 * d(xt, yt, "y")),
        ]
        M = np.zeros((7, 7))
        b = np.zeros(7)
        for r, row in enumerate(rows):
            for k in range(7):
                M[r, k] = row(lambda x, y, w, k=k: self._hom(k, x, y, w))
            b[r] = -row(lambda x, y, w: self._part(x, y, w))
        self.c = np.linalg.solve(M, b)

    def _part(self, x, y, w):
        A = self.A
        L = np.log(x)
        if w == "f":
            return x ** 4 / 8 + A * (0.5 * x ** 2 * L - x ** 4 / 8)
        if w == "x":
            return x ** 3 / 2 + A * (x * L + x / 2 - x ** 3 / 2)
        if w == "xx":
            return 1.5 * x ** 2 + A * (L + 1.5 - 1.5 * x ** 2)
        return 0.0 * x

    @staticmethod
    def _hom(k, x, y, w):
        L = np.log(x)
        x2, y2 = x * x, y * y
        tab = {
            0: dict(f=1.0 + 0 * x, x=0 * x, xx=0 * x, y=0 * x, yy=0 * x),
            1: dict(f=x2, x=2 * x, xx=2 + 0 * x, y=0 * x, yy=0 * x),
            2: dict(f=y2 - x2 * L, x=-2 * x * L - x, xx=-2 * L - 3, y=2 * y, yy=2 + 0 * x),
            3: dict(f=x2 ** 2 - 4 * x2 * y2, x=4 * x ** 3 - 8 * x * y2, xx=12 * x2 - 8 * y2,
                    y=-8 * x2 * y, yy=-8 * x2),
            4: dict(f=2 * y2 ** 2 - 9 * y2 * x2 + 3 * x2 ** 2 * L - 12 * x2 * y2 * L,
                    x=-30 * x * y2 + 12 * x ** 3 * L + 3 * x ** 3 - 24 * x * y2 * L,
                    xx=-54 * y2 + 36 * x2 * L + 21 * x2 - 24 * y2 * L,
                    y=8 * y ** 3 - 18 * y * x2 - 24 * x2 * y * L,
                    yy=24 * y2 - 18 * x2 - 24 * x2 * L),
            5: dict(f=x ** 6 - 12 * x2 ** 2 * y2 + 8 * x2 * y2 ** 2,
                    x=6 * x ** 5 - 48 * x ** 3 * y2 + 16 * x * y2 ** 2,
                    xx=30 * x2 ** 2 - 144 * x2 * y2 + 16 * y2 ** 2,
                    y=-24 * x2 ** 2 * y + 32 * x2 * y ** 3,
                    yy=-24 * x2 ** 2 + 96 * x2 * y2),
            6: dict(f=8 * y ** 6 - 140 * y2 ** 2 * x2 + 75 * y2 * x2 ** 2 - 15 * x ** 6 * L
                    + 180 * x2 ** 2 * y2 * L - 120 * x2 * y2 ** 2 * L,
                    x=-400 * x * y2 ** 2 + 480 * x ** 3 * y2 - 90 * x ** 5 * L - 15 * x ** 5
                    + 720 * x ** 3 * y2 * L - 240 * x * y2 ** 2 * L,
                    xx=-640 * y2 ** 2 + 2160 * x2 * y2 - 450 * x2 ** 2 * L - 165 * x2 ** 2
                    + 2160 * x2 * y2 * L - 240 * y2 ** 2 * L,
                    y=48 * y ** 5 - 560 * y ** 3 * x2 + 150 * y * x2 ** 2 + 360 * x2 ** 2 * y * L
                    - 480 * x2 * y ** 3 * L,
                    yy=240 * y2 ** 2 - 1680 * y2 * x2 + 150 * x2 ** 2 + 360 * x2 ** 2 * L
                    - 1440 * x2 * y2 * L),
        }
        return tab[k][w]

    def Psi(self, x, y, w="f"):
        out = self._part(x, y, w) if w in ("f", "x", "xx") else 0.0 * x
        for k in range(7):
            out = out + self.c[k] * self._hom(k, x, y, w)
        return out


class SolovevPsi:
    """Physical-units evaluator psi(R, Z) = psi0 * Psi(R/R0, Z/R0) with derivatives."""

    def __init__(self, cf, R0, psi0):
        self.cf, self.R0, self.psi0 = cf, R0, psi0

    def __call__(self, R, Z, dR=0, dZ=0):
        x, y = np.asarray(R) / self.R0, np.asarray(Z) / self.R0
        s = self.psi0 / self.R0 ** (dR + dZ)
        key = {(0, 0): "f", (1, 0): "x", (2, 0): "xx", (0, 1): "y", (0, 2): "yy"}.get((dR, dZ))
        if key is not None:
            return s * self.cf.Psi(x, y, key)
        if (dR, dZ) == (1, 1):   # mixed derivative by central difference of the analytic d/dy
            h = 1e-5
            return s * (self.cf.Psi(x + h, y, "y") - self.cf.Psi(x - h, y, "y")) / (2 * h)
        raise ValueError("derivative not available")
