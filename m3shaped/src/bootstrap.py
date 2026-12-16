"""
bootstrap.py : flux-surface averages, trapped fraction and Sauter bootstrap current
for the Module 2 fixed-boundary Grad-Shafranov equilibria.

Author: Manav S. Thompson (fusion physics portfolio, Module 8)

Reuses gs_solver.py from Module 2 unchanged (solver, tracing, q profile).

Conventions (same as Module 2): psi is poloidal flux per radian, maximum on axis,
psiN = 1 - psi/psi_axis. B_pol = grad psi x grad phi, B_tor = F/R.
Flux-surface average: <A> = int A dl/B_p / int dl/B_p. Along a ray from the axis,
dl/|grad psi| = r dtheta/|dpsi/dr|, so dl/B_p = R r dtheta / |dpsi/dr|.
"""
import numpy as np
from scipy.integrate import solve_ivp

from gs_solver import MU0

E_CHARGE = 1.602176634e-19


# ---------------------------------------------------------------------------
# Trapped fraction (exact flux-surface formula)
#   f_t = 1 - (3/4) <B^2> int_0^{1/Bmax} lambda dlambda / <sqrt(1 - lambda B)>
# ---------------------------------------------------------------------------
def trapped_fraction(B, w, nlam=256):
    """B, w: arrays (..., ntheta) of field strength and flux-surface weights
    (any normalisation). Returns f_t with shape (...)."""
    B = np.asarray(B, float)
    w = np.asarray(w, float)
    wn = w / w.sum(axis=-1, keepdims=True)
    B2 = np.sum(wn * B * B, axis=-1)
    Bmax = B.max(axis=-1)
    # substitution lambda = (1 - s^2)/Bmax, s in [0, 1]: lambda dlambda = (1 - s^2) 2 s ds / Bmax^2
    # this clusters points near lambda = 1/Bmax where <sqrt(1 - lambda B)> has a sqrt-type corner
    xg, wg = np.polynomial.legendre.leggauss(nlam)
    s = 0.5 * (xg + 1.0)
    ws = 0.5 * wg
    lam = (1.0 - s ** 2)[:, None] / Bmax[None, ...] if B.ndim > 1 else (1.0 - s ** 2) / Bmax
    out = np.zeros(B2.shape)
    for k in range(nlam):
        lk = lam[k]
        arg = np.clip(1.0 - (lk[..., None] if B.ndim > 1 else lk) * B, 0.0, None)
        avg = np.sum(wn * np.sqrt(arg), axis=-1)
        out += ws[k] * (1.0 - s[k] ** 2) * 2.0 * s[k] / (Bmax ** 2) / avg
    return 1.0 - 0.75 * B2 * out


def ft_circular_analytic(eps, ntheta=2048, nlam=256):
    """Large-aspect-ratio circular model: B = B0/(1 + eps cos th), dl/B_p ~ (1 + eps cos th) dth."""
    eps = np.atleast_1d(np.asarray(eps, float))
    th = np.linspace(0, 2 * np.pi, ntheta, endpoint=False)
    B = 1.0 / (1.0 + eps[:, None] * np.cos(th)[None, :])
    w = 1.0 + eps[:, None] * np.cos(th)[None, :]
    return trapped_fraction(B, w, nlam)


def ft_linliu_miller(eps):
    """Lin-Liu and Miller (1995) circular-surface fit, used only as a cross-check:
    f_t ~ 1 - (1 - eps)^2 / (sqrt(1 - eps^2) (1 + 1.46 sqrt(eps)))."""
    eps = np.asarray(eps, float)
    return 1.0 - (1.0 - eps) ** 2 / (np.sqrt(1.0 - eps ** 2) * (1.0 + 1.46 * np.sqrt(eps)))


# ---------------------------------------------------------------------------
# Flux-surface quantities from a Module 2 Equilibrium object
# ---------------------------------------------------------------------------
def surface_quantities(eq, x, ntheta=512, nlam=256):
    """x: psiN values (0 < x <= 1). Returns dict of arrays."""
    x = np.atleast_1d(np.asarray(x, float))
    TH, r, R, Z = eq.trace(x, ntheta)
    gR, gZ = eq.ev(R, Z, 1, 0), eq.ev(R, Z, 0, 1)
    dpsidr = gR * np.cos(TH) + gZ * np.sin(TH)
    grad2 = gR ** 2 + gZ ** 2
    F = eq.F_func(np.clip(x, 0, 1))
    B2 = (F[:, None] ** 2 + grad2) / R ** 2
    B = np.sqrt(B2)
    wl = R * r / np.abs(dpsidr)                # dl / B_p per dtheta
    dth = 2 * np.pi / ntheta
    S = wl.sum(axis=1) * dth                   # int dl/B_p = (1/2pi) dV/dpsi
    avg = lambda A: np.sum(A * wl, axis=1) * dth / S
    psi_ax = eq.psi_axis
    dVdpsi = 2 * np.pi * S                     # per unit |psi| (Wb/rad)
    dVdpsiN = dVdpsi * abs(psi_ax)
    q = F / (2 * np.pi) * np.sum(r / (R * np.abs(dpsidr)), axis=1) * dth
    Rmax, Rmin = R.max(axis=1), R.min(axis=1)
    eps = (Rmax - Rmin) / (Rmax + Rmin)
    ft = trapped_fraction(B, wl, nlam)
    return dict(x=x, F=F, q=q, B2avg=avg(B2), Bavg=avg(B), Bmax=B.max(axis=1), Bmin=B.min(axis=1),
                R2inv=avg(1.0 / R ** 2), Rinv=avg(1.0 / R), eps=eps, ft=ft, dVdpsiN=dVdpsiN,
                Rgeo=0.5 * (Rmax + Rmin), Rout=Rmax)


def q_field_line(eq, psiN0, nturns=3):
    """q from direct 3-D field-line integration: start on the outboard midplane at psiN0,
    integrate dR/dphi = R B_R/B_phi, dZ/dphi = R B_Z/B_phi, and measure the toroidal angle
    per poloidal transit (successive upward crossings of Z = Z_axis on the outboard side)."""
    TH, r, R, Z = eq.trace([psiN0], 4)
    R0s, Z0s = float(R[0, 0]), float(Z[0, 0])       # theta = 0: outboard midplane
    F = float(eq.F_func(psiN0))

    def rhs(phi, y):
        Rr, Zz = y
        BR = -eq.ev(Rr, Zz, 0, 1) / Rr
        BZ = eq.ev(Rr, Zz, 1, 0) / Rr
        Bphi = F / Rr
        return [Rr * BR / Bphi, Rr * BZ / Bphi]

    def ev_cross(phi, y):
        return y[1] - eq.Z_axis
    ev_cross.direction = -1.0 if eq.ev(R0s, Z0s, 1, 0) < 0 else 1.0   # B_Z = psi_R / R sets the sense

    sol = solve_ivp(rhs, (0, 2 * np.pi * 10 * nturns), [R0s, Z0s], events=ev_cross,
                    rtol=1e-11, atol=1e-12, method="DOP853")
    ph = sol.t_events[0]
    yR = sol.y_events[0][:, 0]
    ph = ph[(yR > eq.R_axis) & (ph > 1e-6)]
    if ph.size < nturns:
        return np.nan, np.nan
    q = ph[nturns - 1] / (2 * np.pi * nturns)
    Rend = sol.y_events[0][(yR > eq.R_axis) & (sol.t_events[0] > 1e-6)][nturns - 1]
    drift = float(abs(eq.psiN(Rend[0], Rend[1]) - psiN0))
    return float(q), drift


# ---------------------------------------------------------------------------
# Sauter, Angioni and Lin-Liu, Phys. Plasmas 6, 2834 (1999); erratum 9, 5140 (2002)
# ---------------------------------------------------------------------------
def F31(X, Z):
    return ((1 + 1.4 / (Z + 1)) * X - 1.9 / (Z + 1) * X ** 2
            + 0.3 / (Z + 1) * X ** 3 + 0.2 / (Z + 1) * X ** 4)


def F32_ee(X, Z):
    return ((0.05 + 0.62 * Z) / (Z * (1 + 0.44 * Z)) * (X - X ** 4)
            + 1 / (1 + 0.22 * Z) * (X ** 2 - X ** 4 - 1.2 * (X ** 3 - X ** 4))
            + 1.2 / (1 + 0.5 * Z) * X ** 4)


def F32_ei(X, Z):
    return (-(0.56 + 1.93 * Z) / (Z * (1 + 0.44 * Z)) * (X - X ** 4)
            + 4.95 / (1 + 2.48 * Z) * (X ** 2 - X ** 4 - 0.55 * (X ** 3 - X ** 4))
            - 1.2 / (1 + 0.5 * Z) * X ** 4)


def sauter_coeffs(ft, Z=1.0, nue=0.0, nui=0.0):
    """L31, L32, L34, alpha. nue = nu*_e, nui = nu*_i (0 = collisionless)."""
    ft = np.asarray(ft, float)
    nue = np.asarray(nue, float) * np.ones_like(ft)
    nui = np.asarray(nui, float) * np.ones_like(ft)
    sq = np.sqrt(nue)
    f31 = ft / (1 + (1 - 0.1 * ft) * sq + 0.5 * (1 - ft) * nue / Z)
    f32ee = ft / (1 + 0.26 * (1 - ft) * sq + 0.18 * (1 - 0.37 * ft) * nue / np.sqrt(Z))
    f32ei = ft / (1 + (1 + 0.6 * ft) * sq + 0.85 * (1 - 0.37 * ft) * nue * (1 + Z))
    f34 = ft / (1 + (1 - 0.1 * ft) * sq + 0.5 * (1 - 0.5 * ft) * nue / Z)
    L31 = F31(f31, Z)
    L32 = F32_ee(f32ee, Z) + F32_ei(f32ei, Z)
    L34 = F31(f34, Z)
    a0 = -1.17 * (1 - ft) / (1 - 0.22 * ft - 0.19 * ft ** 2)
    sqi = np.sqrt(nui)
    alpha = (((a0 + 0.25 * (1 - ft ** 2) * sqi) / (1 + 0.5 * sqi) + 0.315 * nui ** 2 * ft ** 6)
             / (1 + 0.15 * nui ** 2 * ft ** 6))
    return L31, L32, L34, alpha


def collisionality(q, R, eps, ne, Te_eV, Z=1.0):
    """Sauter 1999 eq. 18: nu*_e and nu*_i (Te = Ti, ni = ne for Z = 1)."""
    lnLe = 31.3 - np.log(np.sqrt(ne) / Te_eV)
    lnLi = 30.0 - np.log(Z ** 3 * np.sqrt(ne) / Te_eV ** 1.5)
    nue = 6.921e-18 * q * R * ne * Z * lnLe / (Te_eV ** 2 * eps ** 1.5)
    nui = 4.90e-18 * q * R * ne * Z ** 4 * lnLi / (Te_eV ** 2 * eps ** 1.5)
    return nue, nui


# ---------------------------------------------------------------------------
# Kinetic profiles consistent with the equilibrium pressure (Te = Ti, ne = ni, Z = 1)
# p = 2 n T. Density shape chosen; T = p / (2 n).
# ---------------------------------------------------------------------------
DENSITY_MODELS = {
    # name: (n/n0 as function of x, d ln n / d x)
    "base: n = n0 (1 - 0.3 psiN^2)": (lambda x: 1 - 0.3 * x ** 2, lambda x: -0.6 * x / (1 - 0.3 * x ** 2)),
    "flat n": (lambda x: np.ones_like(x), lambda x: np.zeros_like(x)),
    "n ~ sqrt(p) (half the gradient in n)": (None, None),   # handled specially
}


def bootstrap_profile(eq, sq, density="base: n = n0 (1 - 0.3 psiN^2)", n0=1.0e20,
                      Z=1.0, collisional=False):
    """Returns dict with <j_bs.B>, <j.B> (equilibrium), and the profile pieces.
    Gradients are taken analytically in psiN from the Module 2 profile polynomials."""
    x = sq["x"]
    a_p, c_F, psi_ax = eq.meta["a_p"], eq.meta["c_F"], eq.psi_axis
    prof = eq.meta["profiles"]
    p = eq.p_func(x)
    dp_dx = -a_p * psi_ax * prof.fp(x)              # dp/dpsiN (< 0)
    dlnp_dx = dp_dx / p
    if density.startswith("n ~ sqrt(p)"):
        p0 = float(eq.p_func(0.0))
        n_rel = np.sqrt(p / p0)
        dlnn_dx = 0.5 * dlnp_dx
    else:
        fn, fdn = DENSITY_MODELS[density]
        n_rel, dlnn_dx = fn(x), fdn(x)
    ne = n0 * n_rel
    T_J = p / (2 * ne)
    Te_eV = T_J / E_CHARGE
    dlnT_dx = dlnp_dx - dlnn_dx
    ft = sq["ft"]
    if collisional:
        nue, nui = collisionality(sq["q"], sq["Rgeo"], sq["eps"], ne, Te_eV, Z)
    else:
        nue = nui = np.zeros_like(x)
    L31, L32, L34, alpha = sauter_coeffs(ft, Z, nue, nui)
    pe = 0.5 * p
    Rpe = 0.5
    # Sauter uses psi increasing outward: psi_S = -psi, d/dpsi_S = (1/psi_ax) d/dpsiN.
    d = 1.0 / psi_ax
    F = sq["F"]
    jBbs = -F * pe * (L31 / Rpe * dlnp_dx * d + L32 * dlnT_dx * d
                      + L34 * alpha * (1 - Rpe) / Rpe * dlnT_dx * d)
    # pieces (for the figure / table)
    parts = dict(L31_term=-F * pe * L31 / Rpe * dlnp_dx * d,
                 L32_term=-F * pe * L32 * dlnT_dx * d,
                 L34_term=-F * pe * L34 * alpha * (1 - Rpe) / Rpe * dlnT_dx * d)
    # equilibrium <j.B> = F p' + F' <B^2>/mu0, in the code's psi convention (p' = a_p fp)
    pprime = a_p * prof.fp(x)
    FFp = MU0 * c_F * prof.fF(x)
    jB_eq = F * pprime + (FFp / F) * sq["B2avg"] / MU0
    return dict(jB_bs=jBbs, jB_eq=jB_eq, ne=ne, Te_eV=Te_eV, nue=nue, nui=nui,
                L31=L31, L32=L32, L34=L34, alpha=alpha, **parts)


def toroidal_current_from_jB(jB, sq):
    """Toroidal current inside each surface for a current j = K(psi) B (+ divergence-free
    Pfirsch-Schlueter part, which carries no net toroidal current), K = <j.B>/<B^2>.
    dI/dpsiN = K F <1/R^2> (dV/dpsiN) / (2 pi). Returns dI/dpsiN (A per unit psiN)."""
    K = jB / sq["B2avg"]
    return K * sq["F"] * sq["R2inv"] * sq["dVdpsiN"] / (2 * np.pi)


def equilibrium_dI(eq, sq):
    """Equilibrium toroidal current density per unit psiN: dI/dpsiN = <J_phi/R> dV/dpsiN / (2 pi)."""
    a_p, c_F = eq.meta["a_p"], eq.meta["c_F"]
    prof = eq.meta["profiles"]
    x = sq["x"]
    # J_phi / R = a_p fp + c_F fF / R^2
    JR = a_p * prof.fp(x) + c_F * prof.fF(x) * sq["R2inv"]
    return JR * sq["dVdpsiN"] / (2 * np.pi)
