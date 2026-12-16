"""field.py : magnetic field of a saved Module 2 Grad-Shafranov equilibrium, in the
interface the Module 3 pushers (orbits.py) expect.

Module 2 convention: B = grad(psi) x grad(phi) + F(psi) grad(phi), psi = R A_phi, so
    B_R = -psi_Z / R,  B_Z = psi_R / R,  B_phi = F / R,
and the toroidal canonical momentum is P_phi = m R v_phi + Q psi.
psi comes from a bicubic spline (RectBivariateSpline, s = 0) of the gridded solution.
F(psiN) is a cubic spline of the solver's own F profile, held at F(0) / F(1) outside [0, 1].
div B = 0 holds identically for this construction (mixed spline derivatives commute);
the code checks it numerically anyway.
"""
import numpy as np
from scipy.interpolate import RectBivariateSpline, CubicSpline


class ShapedField:
    def __init__(self, npz_path):
        d = np.load(npz_path)
        self.d = d
        self.Rg, self.Zg = d["R"], d["Z"]
        self.sp = RectBivariateSpline(self.Rg, self.Zg, d["psi"], kx=3, ky=3, s=0)
        self.psi_axis = float(d["psi_axis"])
        self.R_axis, self.Z_axis = float(d["R_axis"]), float(d["Z_axis"])
        self.R0 = self.R_axis            # used by orbits.py only for minor-radius stop tests
        self.Fs = CubicSpline(d["xF"], d["F"])
        self.dFs = self.Fs.derivative()
        self.F0, self.F1 = float(d["F"][0]), float(d["F"][-1])
        self.Rb, self.Zb = d["Rb"], d["Zb"]
        self.q0_m2, self.q95_m2 = float(d["q0"]), float(d["q95"])
        self.delta = float(d["delta"])

    # ---- flux and F
    def psi(self, R, Z):
        return self.sp.ev(R, Z)

    def psiN(self, R, Z):
        return 1.0 - self.sp.ev(R, Z) / self.psi_axis

    def F_and_dF(self, psi):
        """F and dF/dpsi for psi values."""
        x = 1.0 - psi / self.psi_axis
        xc = np.clip(x, 0.0, 1.0)
        F = self.Fs(xc)
        dFdx = np.where((x > 0) & (x < 1), self.dFs(xc), 0.0)
        return F, -dFdx / self.psi_axis

    # ---- field
    def B_cyl(self, R, Z):
        p = self.sp.ev(R, Z)
        pR = self.sp.ev(R, Z, dx=1)
        pZ = self.sp.ev(R, Z, dy=1)
        F, _ = self.F_and_dF(p)
        return -pZ / R, F / R, pR / R

    def B_cart(self, x, y, z):
        R = np.sqrt(x * x + y * y)
        c, s = x / R, y / R
        BR, Bphi, BZ = self.B_cyl(R, z)
        return BR * c - Bphi * s, BR * s + Bphi * c, BZ

    def Bmag(self, R, Z):
        BR, Bp, BZ = self.B_cyl(R, Z)
        return np.sqrt(BR * BR + Bp * Bp + BZ * BZ)

    def Bpol(self, R, Z):
        BR, Bp, BZ = self.B_cyl(R, Z)
        return np.hypot(BR, BZ)

    def gc_terms(self, R, Z):
        """|B|, b (R, phi, Z), d|B|/dR, d|B|/dZ, curl b (R, phi, Z). Axisymmetric."""
        ev = self.sp.ev
        p = ev(R, Z)
        pR, pZ = ev(R, Z, dx=1), ev(R, Z, dy=1)
        pRR, pRZ, pZZ = ev(R, Z, dx=2), ev(R, Z, dx=1, dy=1), ev(R, Z, dy=2)
        F, Fp = self.F_and_dF(p)
        iR = 1.0 / R
        BR, BP, BZ = -pZ * iR, F * iR, pR * iR
        dBR_dR = -pRZ * iR + pZ * iR * iR
        dBR_dZ = -pZZ * iR
        dBZ_dR = pRR * iR - pR * iR * iR
        dBZ_dZ = pRZ * iR
        dBP_dR = Fp * pR * iR - F * iR * iR
        dBP_dZ = Fp * pZ * iR
        B = np.sqrt(BR * BR + BP * BP + BZ * BZ)
        iB = 1.0 / B
        gR = (BR * dBR_dR + BP * dBP_dR + BZ * dBZ_dR) * iB
        gZ = (BR * dBR_dZ + BP * dBP_dZ + BZ * dBZ_dZ) * iB
        bR, bP, bZ = BR * iB, BP * iB, BZ * iB
        dbR_dZ = (dBR_dZ - bR * gZ) * iB
        dbZ_dR = (dBZ_dR - bZ * gR) * iB
        dbP_dR = (dBP_dR - bP * gR) * iB
        dbP_dZ = (dBP_dZ - bP * gZ) * iB
        cR = -dbP_dZ
        cP = dbR_dZ - dbZ_dR
        cZ = bP * iR + dbP_dR
        return B, bR, bP, bZ, gR, gZ, cR, cP, cZ

    # ---- geometry helpers
    def outboard_R(self, psiN_target):
        """R on the outboard midplane (Z = Z_axis) where psiN = target (bisection)."""
        x = np.atleast_1d(np.asarray(psiN_target, float))
        lo = np.full(x.shape, self.R_axis)
        hi = np.full(x.shape, self.Rb.max() + 0.05)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            f = self.psiN(mid, np.full(mid.shape, self.Z_axis)) - x
            hi = np.where(f > 0, mid, hi)
            lo = np.where(f > 0, lo, mid)
        return 0.5 * (lo + hi)

    def trace_surface(self, psiN_target, ntheta=1024):
        """Points on the flux surface psiN = target along rays from the axis."""
        th = np.linspace(0, 2 * np.pi, ntheta, endpoint=False)
        c, s = np.cos(th), np.sin(th)
        thb = np.arctan2(self.Zb - self.Z_axis, self.Rb - self.R_axis)
        rb = np.hypot(self.Rb - self.R_axis, self.Zb - self.Z_axis)
        o = np.argsort(thb)
        rbi = np.interp(np.mod(th + np.pi, 2 * np.pi) - np.pi, thb[o], rb[o], period=2 * np.pi)
        lo = np.zeros(ntheta)
        hi = 1.02 * rbi
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            f = self.psiN(self.R_axis + mid * c, self.Z_axis + mid * s) - psiN_target
            hi = np.where(f > 0, mid, hi)
            lo = np.where(f > 0, lo, mid)
        r = 0.5 * (lo + hi)
        return th, r, self.R_axis + r * c, self.Z_axis + r * s
