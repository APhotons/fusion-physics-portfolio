"""
pedestal.py : Module 8 follow-up 2. H-mode pedestal pressure profile, kinetic profiles with a
density pedestal, and the Sauter bootstrap current with finite collisionality.

Author: Manav S. Thompson (fusion physics portfolio, Module 8)

Pressure shape (psiN = x, p = a_p psi_axis Gp(x), p(1) = 0 on the fixed boundary):
    P(x) = c (1 - x)^2 + h [S(x) - S(1)],   S(x) = (1 - tanh((x - x_mid)/w)) / 2
with x_mid = 0.97, w = 0.025 (pedestal full width 2w = 0.05, top at x_mid - w = 0.945).
fp = -dP/dx is what the Module 2 solver calls p'(psi) shape.
"""
import numpy as np

from gs_solver import PolyProfiles, MU0
import bootstrap as bs

E = 1.602176634e-19


class PedestalProfiles:
    def __init__(self, c=1.0, h=0.57, x_mid=0.97, w=0.025):
        self.c, self.h, self.xm, self.w = c, h, x_mid, w
        self.S1 = self.S(1.0)
        poly = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
        self.fF, self.GF = poly.fF, poly.GF          # FF' shape unchanged from Module 2

    def S(self, x):
        return 0.5 * (1 - np.tanh((np.asarray(x, float) - self.xm) / self.w))

    def P(self, x):
        x = np.asarray(x, float)
        return self.c * (1 - x) ** 2 + self.h * (self.S(x) - self.S1)

    def Gp(self, x):                                  # int_x^1 fp = P(x) - P(1) = P(x)
        return self.P(x)

    def fp(self, x):
        x = np.asarray(x, float)
        return 2 * self.c * (1 - x) + self.h * 0.5 / self.w / np.cosh((x - self.xm) / self.w) ** 2

    @property
    def x_top(self):
        return self.xm - self.w

    def ped_ratio(self):
        return float(self.P(self.x_top) / self.P(0.0))


def tune_h(target=0.30, **kw):
    lo, hi = 0.01, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if PedestalProfiles(h=mid, **kw).ped_ratio() < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


class Kinetics:
    """Density shape with a pedestal at the same place as the pressure pedestal:
        g(x) = f_sep + (1 - f_sep) U(x) + 0.2 (1 - x^2),  U = (S(x) - S(1)) / (S(0) - S(1))
    n(x) = n_ped g(x) / g(x_top). T = p / (2 n) (Te = Ti, ne = ni, Z = 1).
    mode 'n_ped': n_ped given, T follows from p. mode 'T_ped': T_ped given, n_ped follows."""

    def __init__(self, prof, mode="n_ped", n_ped=0.8e20, T_ped_keV=4.5, f_sep=0.4):
        self.prof, self.mode, self.n_ped_in, self.T_ped_in, self.f_sep = prof, mode, n_ped, T_ped_keV, f_sep
        S0, S1 = prof.S(0.0), prof.S1
        self.U = lambda x: (prof.S(x) - S1) / (S0 - S1)

    def g(self, x):
        x = np.asarray(x, float)
        return self.f_sep + (1 - self.f_sep) * self.U(x) + 0.2 * (1 - x ** 2)

    def profiles(self, eq, x):
        xt = self.prof.x_top
        if self.mode == "n_ped":
            n_ped = self.n_ped_in
        else:
            n_ped = float(eq.p_func(xt)) / (2 * self.T_ped_in * 1e3 * E)
        n = n_ped * self.g(x) / self.g(xt)
        hh = 1e-6
        dlnn = (np.log(self.g(x + hh)) - np.log(self.g(x - hh))) / (2 * hh)
        return n, dlnn, n_ped


def sauter_jB(eq, sq, kin, collisional=True, Z=1.0):
    """<j_bs.B> from Sauter et al. 1999 (+2002 erratum) with Te = Ti, analytic dp/dpsiN."""
    x = sq["x"]
    prof = eq.meta["profiles"]
    psi_ax = eq.psi_axis
    p = eq.p_func(x)
    dlnp = -eq.meta["a_p"] * psi_ax * prof.fp(x) / p
    n, dlnn, n_ped = kin.profiles(eq, x)
    T_eV = p / (2 * n) / E
    dlnT = dlnp - dlnn
    if collisional:
        nue, nui = bs.collisionality(sq["q"], sq["Rgeo"], sq["eps"], n, T_eV, Z)
    else:
        nue = nui = np.zeros_like(x)
    L31, L32, L34, alpha = bs.sauter_coeffs(sq["ft"], Z, nue, nui)
    pe, Rpe, d = 0.5 * p, 0.5, 1.0 / psi_ax
    jB = -sq["F"] * pe * (L31 / Rpe * dlnp * d + L32 * dlnT * d + L34 * alpha * (1 - Rpe) / Rpe * dlnT * d)
    return dict(jB_bs=jB, ne=n, Te_eV=T_eV, nue=nue, nui=nui, n_ped=n_ped, L31=L31, L32=L32, L34=L34,
                alpha=alpha)


def shear(sq, psi_ax):
    """Magnetic shear s = (rho/q) dq/drho with rho = sqrt(toroidal flux / edge toroidal flux).
    dPhi/dpsiN = 2 pi q |psi_axis|, so Phi(x) = 2 pi |psi_ax| int_0^x q."""
    x, q = sq["x"], sq["q"]
    xx = np.r_[0.0, x]
    qq = np.r_[q[0], q]
    Phi = np.concatenate([[0.0], np.cumsum(0.5 * (qq[1:] + qq[:-1]) * np.diff(xx))])[1:]
    Phi_edge = Phi[-1] + q[-1] * (1.0 - x[-1])
    rho = np.sqrt(Phi / Phi_edge)
    s = rho / q * np.gradient(q, rho)
    return rho, s
