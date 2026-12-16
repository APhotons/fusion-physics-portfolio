"""fullop.py: full test-particle collision operator (pitch-angle + energy
scattering) for Module 11 part b, plus a numba guiding-center kernel.

Operator (like-species test particle on a Maxwellian background, density n,
temperature T, same mass). x = v / v_T, v_T = sqrt(2 T / m).
Chandrasekhar G(x) = [erf(x) - x erf'(x)] / (2 x^2).
Rates in units of nu_hat = n e^4 lnL / (4 pi eps0^2 m^2 v_T^3)
(Helander and Sigmar 2002 notation):
    nu_D(x)   = nu_hat [erf(x) - G(x)] / x^3       (pitch-angle)
    nu_par(x) = nu_hat 2 G(x) / x^3                (parallel velocity diffusion)
    nu_s(x)   = nu_hat 4 G(x) / x                  (slowing down, equal masses, equal T)
Energy moments of one step (E = m v^2 / 2 = T x^2):
    <dE^2>/dt = 2 D(E) = m^2 v^2 <dv_par^2>/dt = 4 E^2 nu_par = 4 T E nu_E,
                with nu_E = x^2 nu_par = 2 nu_hat G(x) / x
    <dE>/dt   = A(E) = dD/dE + D (1/(2E) - 1/T)        (zero-flux condition)
              = 2 T nu_hat [ erf'(x) - 2 x G(x) ]
    This is exactly the Boozer and Kuo-Petravic energy kick
    dE = -2 nu_E dt [E - (3/2 + d ln nu_E / d ln E) T] +- 2 sqrt(T E nu_E dt).
    (A first version built A from nu_s = 4 nu_hat G/x and relaxed to
    <E> = 0.80 T instead of 1.5 T; it was replaced by this form.)
Monte Carlo kick (Boozer and Kuo-Petravic 1981 style, random sign s = +-1):
    lambda -> lambda (1 - nu_D dt) + s1 sqrt((1 - lambda^2) nu_D dt)
    E      -> E + A dt + s2 sqrt(2 D dt)     (reflected at E = 0)
The stationary state of this energy process is f(E) ~ sqrt(E) exp(-E/T),
because A = dD/dE + D (1/(2E) - 1/T) holds identically (checked numerically
in validate_full.py).
"""
from __future__ import annotations

import math
import numpy as np
import numba as nb

import collide as c
import orbits as ob

TOK = c.TOK
M, QC = c.M, c.QC
SQPI = math.sqrt(math.pi)


@nb.njit(cache=True)
def chandra_G(x):
    if x < 1e-3:
        return 2.0 * x / (3.0 * SQPI)
    return (math.erf(x) - 2.0 * x * math.exp(-x * x) / SQPI) / (2.0 * x * x)


@nb.njit(cache=True)
def rates(x):
    """nu_D, nu_par, nu_s in units of nu_hat."""
    x = max(x, 1e-3)
    G = chandra_G(x)
    return (math.erf(x) - G) / x ** 3, 2.0 * G / x ** 3, 4.0 * G / x


@nb.njit(cache=True)
def energy_moments(E, T):
    """A(E)/nu_hat and D(E)/nu_hat (energy units), E and T in the same units."""
    x = math.sqrt(max(E, 0.0) / T)
    nD, npar, ns = rates(x)
    G = chandra_G(max(x, 1e-3))
    A = 2.0 * T * (2.0 * math.exp(-x * x) / SQPI - 2.0 * x * G)
    D = 2.0 * E * E * npar
    return A, D


@nb.njit(cache=True)
def kick(lam, E, T, nuh_dt, escat=True):
    """One full test-particle kick. Returns new (lam, E). E, T same units."""
    x = math.sqrt(max(E, 0.0) / T)
    nD, npar, ns = rates(x)
    a = min(nD * nuh_dt, 0.2)
    s1 = 1.0 if np.random.random() < 0.5 else -1.0
    lam = lam * (1.0 - a) + s1 * math.sqrt(max(1.0 - lam * lam, 0.0) * a)
    if lam > 1.0:
        lam = 2.0 - lam
    if lam < -1.0:
        lam = -2.0 - lam
    if not escat:
        return lam, E
    G = chandra_G(max(x, 1e-3))
    A = 2.0 * T * (2.0 * math.exp(-x * x) / SQPI - 2.0 * x * G)
    D = 2.0 * E * E * npar
    s2 = 1.0 if np.random.random() < 0.5 else -1.0
    E = E + A * nuh_dt + s2 * math.sqrt(2.0 * D * nuh_dt)
    E = abs(E)
    return lam, E


@nb.njit(parallel=True, cache=True)
def relax_only(lam, E, T, nuh_dt, nsteps, every, seed):
    """Operator alone (no orbit motion). Returns snapshots of lam and E."""
    N = lam.shape[0]
    ns = nsteps // every + 1
    Ls = np.empty((ns, N)); Es = np.empty((ns, N))
    for i in nb.prange(N):
        np.random.seed(seed + i)
        l = lam[i]; e = E[i]
        Ls[0, i] = l; Es[0, i] = e
        k = 1
        for n in range(nsteps):
            l, e = kick(l, e, T, nuh_dt)
            if (n + 1) % every == 0:
                Ls[k, i] = l; Es[k, i] = e
                k += 1
    return Ls, Es


# ------------------------------------------------------------ field (numba)
@nb.njit(cache=True)
def gc_terms(R, Z, R0, a, B0, q0, dq):
    p = 1.0
    x = R - R0
    r2 = x * x + Z * Z
    q = q0 + dq * r2 / a ** 2
    qR = 2.0 * dq * x / a ** 2
    qZ = 2.0 * dq * Z / a ** 2
    F = R0 * R0 + p * r2 / (q * q)
    FR = p * (2.0 * x / q ** 2 - 2.0 * r2 * qR / q ** 3)
    FZ = p * (2.0 * Z / q ** 2 - 2.0 * r2 * qZ / q ** 3)
    sF = math.sqrt(F)
    F32 = F * sF
    B = B0 * sF / R
    dBdR = -B / R + B0 * FR / (2.0 * R * sF)
    dBdZ = B0 * FZ / (2.0 * R * sF)
    bR = p * Z / (q * sF)
    bP = R0 / sF
    bZ = -p * x / (q * sF)
    dbP_dZ = -R0 * FZ / (2.0 * F32)
    dbP_dR = -R0 * FR / (2.0 * F32)
    dbR_dZ = p * (1.0 / (q * sF) - Z * qZ / (q * q * sF) - Z * FZ / (2.0 * q * F32))
    dbZ_dR = -p * (1.0 / (q * sF) - x * qR / (q * q * sF) - x * FR / (2.0 * q * F32))
    cR = -dbP_dZ
    cP = dbR_dZ - dbZ_dR
    cZ = bP / R + dbP_dR
    return B, bR, bP, bZ, dBdR, dBdZ, cR, cP, cZ


@nb.njit(cache=True)
def gc_rhs(R, Z, vpar, mu, m, Q, R0, a, B0, q0, dq):
    B, bR, bP, bZ, gR, gZ, cR, cP, cZ = gc_terms(R, Z, R0, a, B0, q0, dq)
    k = m * vpar / Q
    sR = B * bR + k * cR
    sP = B * bP + k * cP
    sZ = B * bZ + k * cZ
    spar = bR * sR + bP * sP + bZ * sZ
    f = mu / Q
    VR = (vpar * sR + f * bP * gZ) / spar
    VZ = (vpar * sZ - f * bP * gR) / spar
    dv = -mu * (sR * gR + sZ * gZ) / (m * spar)
    return VR, VZ, dv


@nb.njit(cache=True)
def rstar(R, Z, vpar, m, Q, R0, a, B0, q0, dq):
    B, bR, bP, bZ, gR, gZ, cR, cP, cZ = gc_terms(R, Z, R0, a, B0, q0, dq)
    r2 = (R - R0) ** 2 + Z * Z
    psi = B0 * a * a / (2.0 * dq) * math.log((q0 + dq * r2 / a ** 2) / q0)
    ps = psi - m * vpar * R * bP / Q
    qq = q0 * math.exp(ps * 2.0 * dq / (B0 * a * a))
    return a * math.sqrt(max(qq - q0, 0.0) / dq)


@nb.njit(parallel=True, cache=True)
def push_collide(R, Z, vpar, mu, m, Q, R0, a, B0, q0, dq, T_J, nuh, dt, nsteps,
                 every, seed, collide):
    """RK4 guiding-center step then one collision kick, per particle.
    collide: 0 none, 1 pitch-angle only with nu_D(v) (energy frozen), 2 full.
    Saves r*, geometric r and E/T every `every` steps."""
    N = R.shape[0]
    ns = nsteps // every + 1
    RS = np.empty((ns, N), np.float32)
    RG = np.empty((ns, N), np.float32)
    XE = np.empty((ns, N), np.float32)
    nuh_dt = nuh * dt
    for i in nb.prange(N):
        np.random.seed(seed + i)
        r_, z_, v_, mu_ = R[i], Z[i], vpar[i], mu[i]
        B = gc_terms(r_, z_, R0, a, B0, q0, dq)[0]
        E = 0.5 * m * v_ * v_ + mu_ * B
        RS[0, i] = rstar(r_, z_, v_, m, Q, R0, a, B0, q0, dq)
        RG[0, i] = math.hypot(r_ - R0, z_)
        XE[0, i] = E / T_J
        k = 1
        h = dt
        for n in range(nsteps):
            k1 = gc_rhs(r_, z_, v_, mu_, m, Q, R0, a, B0, q0, dq)
            k2 = gc_rhs(r_ + 0.5 * h * k1[0], z_ + 0.5 * h * k1[1], v_ + 0.5 * h * k1[2], mu_, m, Q, R0, a, B0, q0, dq)
            k3 = gc_rhs(r_ + 0.5 * h * k2[0], z_ + 0.5 * h * k2[1], v_ + 0.5 * h * k2[2], mu_, m, Q, R0, a, B0, q0, dq)
            k4 = gc_rhs(r_ + h * k3[0], z_ + h * k3[1], v_ + h * k3[2], mu_, m, Q, R0, a, B0, q0, dq)
            w = h / 6.0
            r_ += w * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            z_ += w * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            v_ += w * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
            if collide > 0:
                B = gc_terms(r_, z_, R0, a, B0, q0, dq)[0]
                E = 0.5 * m * v_ * v_ + mu_ * B
                vv = math.sqrt(2.0 * E / m)
                lam = min(max(v_ / vv, -1.0), 1.0)
                lam, E = kick(lam, E / T_J, 1.0, nuh_dt, collide == 2)
                E *= T_J
                vv = math.sqrt(2.0 * E / m)
                v_ = lam * vv
                mu_ = m * vv * vv * (1.0 - lam * lam) / (2.0 * B)
            if (n + 1) % every == 0:
                B = gc_terms(r_, z_, R0, a, B0, q0, dq)[0]
                RS[k, i] = rstar(r_, z_, v_, m, Q, R0, a, B0, q0, dq)
                RG[k, i] = math.hypot(r_ - R0, z_)
                XE[k, i] = (0.5 * m * v_ * v_ + mu_ * B) / T_J
                k += 1
    return RS, RG, XE


# ------------------------------------------------------------ normalizations
EPS0 = 8.8541878128e-12


def nu_hat_SI(n, T_J, lnL=17.0):
    vT = math.sqrt(2 * T_J / M)
    return n * ob.E_CHARGE ** 4 * lnL / (4 * math.pi * EPS0 ** 2 * M ** 2 * vT ** 3)


def nu_ii_braginskii_SI(n, T_J, lnL=17.0):
    """1/tau_i, Braginskii (NRL: tau_i = 2.09e7 T_eV^1.5 mu^0.5 / (n_cm3 lnL) s)."""
    T_eV = T_J / ob.E_CHARGE
    mu = M / 1.67262192369e-27
    return n * 1e-6 * lnL / (2.09e7 * T_eV ** 1.5 * mu ** 0.5)


# ratio nu_ii(Braginskii) / nu_hat; analytic value 4 / (3 sqrt(2 pi)) = 0.532
BRAG_OVER_NUHAT = nu_ii_braginskii_SI(1e20, ob.KEV) / nu_hat_SI(1e20, ob.KEV)
