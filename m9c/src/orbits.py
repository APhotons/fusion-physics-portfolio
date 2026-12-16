"""orbits.py: charged-particle orbits in a large-aspect-ratio circular tokamak.

Module 3 of a fusion physics portfolio. Library only; run_all.py reproduces
every figure and number.

Contents
  * Tokamak: analytic axisymmetric field. B_phi = B0 R0 / R and a poloidal
    field built from a flux function psi(r), so div B = 0 exactly and the
    toroidal canonical momentum is an exact invariant of the true motion.
  * UniformField: constant B along z (validation).
  * boris_push: full-orbit Boris pusher (optionally relativistic), vectorised
    over particles, Cartesian coordinates.
  * gc_push: guiding-center pusher (drift-kinetic equations with B*,
    Littlejohn / Cary-Brizard form), RK4, cylindrical coordinates.
  * Diagnostics and analytic estimates (gyration, drifts, banana width,
    bounce period, trapped fraction).

Conventions
  Cylindrical (R, phi, Z) is right handed: R_hat x phi_hat = Z_hat.
  Minor radius r = sqrt((R-R0)^2 + Z^2), poloidal angle theta = atan2(Z, R-R0).
  B_pol = grad(phi) x grad(psi), with dpsi/dr = B0 r / q(r), so
      B_R =  B0 Z / (q R),  B_Z = -B0 (R - R0) / (q R).
  The vector potential is A_phi = -psi / R, so the toroidal canonical
  momentum is P_phi = m R v_phi - Q psi (Q = particle charge).
  With B0 > 0 the plasma current flows in the -phi direction.
  q(r) = q0 + (qa - q0) (r/a)^2 is the large-aspect-ratio safety factor
  r B_phi / (R0 B_pol), which this field satisfies exactly at every point.
  The true field-line winding number is q / sqrt(1 - eps^2), within 4.5%
  of q for eps < 0.3.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ellipk

# ---------------------------------------------------------------- constants
E_CHARGE = 1.602176634e-19          # C
C_LIGHT = 299792458.0               # m/s
MU0 = 1.25663706212e-6              # H/m
M_DEUTERON = 3.3435837724e-27       # kg (CODATA 2018)
M_ALPHA = 6.6446573357e-27          # kg (CODATA 2018)
KEV = 1.0e3 * E_CHARGE              # J

SPECIES = {
    "deuteron": (M_DEUTERON, 1.0 * E_CHARGE),
    "alpha": (M_ALPHA, 2.0 * E_CHARGE),
}


def speed_from_energy(E_J, m, relativistic=False):
    """Speed for kinetic energy E_J (joules)."""
    if not relativistic:
        return np.sqrt(2.0 * E_J / m)
    gamma = 1.0 + E_J / (m * C_LIGHT ** 2)
    return C_LIGHT * np.sqrt(1.0 - 1.0 / gamma ** 2)


# ---------------------------------------------------------------- fields
class Tokamak:
    """Large-aspect-ratio circular tokamak with q(r) = q0 + (qa-q0)(r/a)^2."""

    def __init__(self, R0, a, B0, q0, qa, name="tokamak", poloidal=True):
        self.R0, self.a, self.B0 = float(R0), float(a), float(B0)
        self.q0, self.qa = float(q0), float(qa)
        self.dq = self.qa - self.q0
        self.name = name
        self.p = 1.0 if poloidal else 0.0

    # --- profile and flux
    def q_of_r(self, r):
        return self.q0 + self.dq * (np.asarray(r) / self.a) ** 2

    def psi_of_r(self, r):
        r = np.asarray(r, dtype=float)
        if self.p == 0.0:
            return np.zeros_like(r)
        if abs(self.dq) < 1e-14:
            return self.B0 * r ** 2 / (2.0 * self.q0)
        return self.B0 * self.a ** 2 / (2.0 * self.dq) * np.log(self.q_of_r(r) / self.q0)

    def psi(self, R, Z):
        return self.psi_of_r(np.hypot(R - self.R0, Z))

    def dpsi_dr(self, r):
        return self.p * self.B0 * r / self.q_of_r(r)

    @property
    def Ip_cyl(self):
        """Plasma current (A) of a circular cylinder with edge safety factor qa."""
        return 2.0 * np.pi * self.a ** 2 * self.B0 / (MU0 * self.R0 * self.qa)

    def describe(self):
        return dict(name=self.name, R0=self.R0, a=self.a, B0=self.B0,
                    q0=self.q0, qa=self.qa, Ip_cyl_MA=self.Ip_cyl / 1e6,
                    poloidal_field=bool(self.p))

    # --- field components
    def B_cyl(self, R, Z):
        x = R - self.R0
        q = self.q0 + self.dq * (x * x + Z * Z) / self.a ** 2
        BR = self.p * self.B0 * Z / (q * R)
        BZ = -self.p * self.B0 * x / (q * R)
        Bphi = self.B0 * self.R0 / R
        return BR, Bphi, BZ

    def B_cart(self, x, y, z):
        R = np.sqrt(x * x + y * y)
        c, s = x / R, y / R
        BR, Bphi, BZ = self.B_cyl(R, z)
        return BR * c - Bphi * s, BR * s + Bphi * c, BZ

    def Bmag(self, R, Z):
        BR, Bphi, BZ = self.B_cyl(R, Z)
        return np.sqrt(BR * BR + Bphi * Bphi + BZ * BZ)

    def gc_terms(self, R, Z):
        """|B|, unit vector b, grad|B| and curl b in (R, phi, Z) components.

        Analytic. On a flux surface |B| = (B0/R) sqrt(R0^2 + r^2/q^2).
        """
        R0, a, B0, p = self.R0, self.a, self.B0, self.p
        x = R - R0
        r2 = x * x + Z * Z
        q = self.q0 + self.dq * r2 / a ** 2
        qR = 2.0 * self.dq * x / a ** 2
        qZ = 2.0 * self.dq * Z / a ** 2
        F = R0 * R0 + p * r2 / (q * q)
        FR = p * (2.0 * x / q ** 2 - 2.0 * r2 * qR / q ** 3)
        FZ = p * (2.0 * Z / q ** 2 - 2.0 * r2 * qZ / q ** 3)
        sF = np.sqrt(F)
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


class UniformField:
    """Constant magnetic field B0 along +z."""

    def __init__(self, B0):
        self.B0 = float(B0)

    def B_cart(self, x, y, z):
        return np.zeros_like(x), np.zeros_like(x), np.full_like(x, self.B0)


# ---------------------------------------------------------------- Boris
def _boris_rotate(vx, vy, vz, Bx, By, Bz, k):
    """Boris velocity rotation; k = Q dt / (2 m gamma)."""
    tx, ty, tz = k * Bx, k * By, k * Bz
    t2 = tx * tx + ty * ty + tz * tz
    # v' = v + v x t
    px = vx + (vy * tz - vz * ty)
    py = vy + (vz * tx - vx * tz)
    pz = vz + (vx * ty - vy * tx)
    f = 2.0 / (1.0 + t2)
    sx, sy, sz = f * tx, f * ty, f * tz
    # v+ = v + v' x s
    return (vx + (py * sz - pz * sy),
            vy + (pz * sx - px * sz),
            vz + (px * sy - py * sx))


def boris_push(field, x0, v0, m, Q, dt, nsteps, save_every=1,
               relativistic=False, stop_r=None, tok=None, on_save=None):
    """Full-orbit Boris pusher (E = 0), vectorised over N particles.

    x0, v0 : (N, 3) arrays (m, m/s) at t = 0. The velocity is first rotated
    back by half a step so the leapfrog starts consistently.
    With relativistic=True the rotation uses m*gamma (in a pure magnetic field
    gamma is constant, so this is exact Boris for u = gamma v).

    Saved samples are time centred: velocity v_{n+1/2} together with
    x_{n+1/2} = (x_n + x_{n+1}) / 2, at time (n + 1/2) dt.
    Returns dict with t (S,), x (S, N, 3), v (S, N, 3); if on_save is given it
    is called as on_save(t, xh, v) instead of storing.
    stop_r with tok: particles whose minor radius reaches stop_r are flagged
    lost (first time recorded in 'loss_time') and then frozen.
    """
    x0 = np.atleast_2d(np.asarray(x0, float))
    v0 = np.atleast_2d(np.asarray(v0, float))
    N = x0.shape[0]
    x, y, z = x0[:, 0].copy(), x0[:, 1].copy(), x0[:, 2].copy()
    vx, vy, vz = v0[:, 0].copy(), v0[:, 1].copy(), v0[:, 2].copy()
    if relativistic:
        v2 = vx * vx + vy * vy + vz * vz
        gamma = 1.0 / np.sqrt(1.0 - v2 / C_LIGHT ** 2)
    else:
        gamma = np.ones(N)
    k = Q * dt / (2.0 * m * gamma)
    # half step back: v_{-1/2}
    Bx, By, Bz = field.B_cart(x, y, z)
    vx, vy, vz = _boris_rotate(vx, vy, vz, Bx, By, Bz, -0.5 * k)

    nsave = nsteps // save_every
    store = on_save is None
    if store:
        T = np.empty(nsave)
        X = np.empty((nsave, N, 3))
        V = np.empty((nsave, N, 3))
    alive = np.ones(N, bool)
    loss_time = np.full(N, np.nan)
    j = 0
    for n in range(nsteps):
        Bx, By, Bz = field.B_cart(x, y, z)
        nvx, nvy, nvz = _boris_rotate(vx, vy, vz, Bx, By, Bz, k)
        if stop_r is not None:
            nvx = np.where(alive, nvx, 0.0)
            nvy = np.where(alive, nvy, 0.0)
            nvz = np.where(alive, nvz, 0.0)
        vx, vy, vz = nvx, nvy, nvz
        if (n + 1) % save_every == 0:
            xh = np.stack([x + 0.5 * dt * vx, y + 0.5 * dt * vy, z + 0.5 * dt * vz], -1)
            vh = np.stack([vx, vy, vz], -1)
            if store:
                T[j] = (n + 0.5) * dt
                X[j] = xh
                V[j] = vh
            else:
                on_save((n + 0.5) * dt, xh, vh)
            j += 1
        x = x + dt * vx
        y = y + dt * vy
        z = z + dt * vz
        if stop_r is not None:
            rr = np.hypot(np.hypot(x, y) - tok.R0, z)
            newly = alive & (rr >= stop_r)
            loss_time[newly] = (n + 1) * dt
            alive &= ~newly
    out = dict(loss_time=loss_time, alive=alive, gamma=gamma)
    if store:
        out.update(t=T, x=X, v=V)
    return out


def guiding_center_from_fo(field, x, v, m, Q, gamma=1.0):
    """First-order guiding center X = x + m gamma (v x B) / (Q B^2)."""
    Bx, By, Bz = field.B_cart(x[..., 0], x[..., 1], x[..., 2])
    B2 = Bx * Bx + By * By + Bz * Bz
    c = m * gamma / (Q * B2)
    gx = x[..., 0] + c * (v[..., 1] * Bz - v[..., 2] * By)
    gy = x[..., 1] + c * (v[..., 2] * Bx - v[..., 0] * Bz)
    gz = x[..., 2] + c * (v[..., 0] * By - v[..., 1] * Bx)
    return np.stack([gx, gy, gz], -1)


def fo_invariants(tok, x, v, m, Q, gamma=1.0):
    """Energy (J), magnetic moment mu = m gamma^2 v_perp^2 / (2B) (J/T) and
    P_phi = gamma m R v_phi - Q psi for full-orbit samples (..., 3)."""
    X, Y, Zc = x[..., 0], x[..., 1], x[..., 2]
    Bx, By, Bz = tok.B_cart(X, Y, Zc)
    B = np.sqrt(Bx * Bx + By * By + Bz * Bz)
    v2 = (v * v).sum(-1)
    vpar = (v[..., 0] * Bx + v[..., 1] * By + v[..., 2] * Bz) / B
    vperp2 = np.maximum(v2 - vpar ** 2, 0.0)
    if np.ndim(gamma) == 0 and gamma == 1.0:
        E = 0.5 * m * v2
    else:
        E = (gamma - 1.0) * m * C_LIGHT ** 2 * np.ones_like(v2)
    mu = m * gamma ** 2 * vperp2 / (2.0 * B)
    R = np.hypot(X, Y)
    vphi = (X * v[..., 1] - Y * v[..., 0]) / R
    Pphi = gamma * m * R * vphi - Q * tok.psi(R, Zc)
    return E, mu, Pphi, vpar


# ---------------------------------------------------------------- guiding center
def gc_rhs(tok, R, Z, vpar, mu, m, Q):
    """Drift-kinetic guiding-center equations (no E field).

    X_dot  = (v_par B* + (mu/Q) b x grad B) / B*_par
    vpar_dot = -(mu/m) (B* . grad B) / B*_par
    B* = B + (m v_par / Q) curl b.
    Returns dR/dt, dphi/dt, dZ/dt, dvpar/dt.
    """
    B, bR, bP, bZ, gR, gZ, cR, cP, cZ = tok.gc_terms(R, Z)
    k = m * vpar / Q
    sR = B * bR + k * cR
    sP = B * bP + k * cP
    sZ = B * bZ + k * cZ
    spar = bR * sR + bP * sP + bZ * sZ
    f = mu / Q
    VR = (vpar * sR + f * bP * gZ) / spar
    VP = (vpar * sP + f * (bZ * gR - bR * gZ)) / spar
    VZ = (vpar * sZ - f * bP * gR) / spar
    dv = -mu * (sR * gR + sZ * gZ) / (m * spar)
    return VR, VP / R, VZ, dv


def gc_push(tok, R, phi, Z, vpar, mu, m, Q, dt, nsteps, save_every=1,
            stop_r=None, on_save=None):
    """RK4 guiding-center pusher, vectorised. Returns dict of saved arrays
    (S, N) for t, R, phi, Z, vpar unless on_save(t, R, phi, Z, vpar) is given.
    stop_r: particles whose minor radius reaches stop_r are flagged lost and
    frozen; 'loss_time' records when."""
    R = np.atleast_1d(np.asarray(R, float)).copy()
    phi = np.atleast_1d(np.asarray(phi, float)).copy()
    Z = np.atleast_1d(np.asarray(Z, float)).copy()
    vpar = np.atleast_1d(np.asarray(vpar, float)).copy()
    mu = np.atleast_1d(np.asarray(mu, float))
    N = R.size
    nsave = nsteps // save_every + 1
    store = on_save is None
    if store:
        out = {k: np.empty((nsave, N)) for k in ("R", "phi", "Z", "vpar")}
        out["t"] = np.empty(nsave)
    alive = np.ones(N, bool)
    loss_time = np.full(N, np.nan)

    def save(j, t):
        if store:
            out["t"][j] = t
            out["R"][j], out["phi"][j], out["Z"][j], out["vpar"][j] = R, phi, Z, vpar
        else:
            on_save(t, R, phi, Z, vpar)

    save(0, 0.0)
    j = 1
    h = dt
    for n in range(nsteps):
        k1 = gc_rhs(tok, R, Z, vpar, mu, m, Q)
        k2 = gc_rhs(tok, R + 0.5 * h * k1[0], Z + 0.5 * h * k1[2], vpar + 0.5 * h * k1[3], mu, m, Q)
        k3 = gc_rhs(tok, R + 0.5 * h * k2[0], Z + 0.5 * h * k2[2], vpar + 0.5 * h * k2[3], mu, m, Q)
        k4 = gc_rhs(tok, R + h * k3[0], Z + h * k3[2], vpar + h * k3[3], mu, m, Q)
        w = h / 6.0
        dR = w * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        dP = w * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        dZ = w * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        dV = w * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        if stop_r is not None:
            dR, dP, dZ, dV = (np.where(alive, d, 0.0) for d in (dR, dP, dZ, dV))
        R, phi, Z, vpar = R + dR, phi + dP, Z + dZ, vpar + dV
        if stop_r is not None:
            rr = np.hypot(R - tok.R0, Z)
            newly = alive & (rr >= stop_r)
            loss_time[newly] = (n + 1) * dt
            alive &= ~newly
        if (n + 1) % save_every == 0:
            save(j, (n + 1) * dt)
            j += 1
    res = dict(loss_time=loss_time, alive=alive)
    if store:
        for k in out:
            out[k] = out[k][:j]
        res.update(out)
    return res


def gc_invariants(tok, R, Z, vpar, mu, m, Q):
    """Energy and P_phi = m v_par R b_phi - Q psi for guiding-center samples."""
    B, bR, bP, bZ = tok.gc_terms(R, Z)[:4]
    E = 0.5 * m * vpar ** 2 + mu * B
    Pphi = m * vpar * R * bP - Q * tok.psi(R, Z)
    return E, Pphi


# ---------------------------------------------------------------- initialisation
def perp_basis(b):
    """Two unit vectors perpendicular to unit vector b (shape (..., 3))."""
    b = np.asarray(b, float)
    ref = np.zeros_like(b)
    ref[..., 2] = 1.0
    use_x = np.abs(b[..., 2]) > 0.9
    ref[use_x] = [1.0, 0.0, 0.0]
    e1 = np.cross(b, ref)
    e1 /= np.linalg.norm(e1, axis=-1, keepdims=True)
    e2 = np.cross(b, e1)
    return e1, e2


def fo_from_gc(field, Xgc, vpar, vperp, phase, m, Q, gamma=1.0):
    """Particle position and velocity whose first-order guiding center is Xgc.

    v = vpar b + vperp (cos(phase) e1 + sin(phase) e2),
    x = Xgc - m gamma (v x B) / (Q B^2), with B evaluated at Xgc.
    """
    Xgc = np.atleast_2d(Xgc)
    Bx, By, Bz = field.B_cart(Xgc[:, 0], Xgc[:, 1], Xgc[:, 2])
    Bv = np.stack([Bx, By, Bz], -1)
    B = np.linalg.norm(Bv, axis=-1)
    b = Bv / B[:, None]
    e1, e2 = perp_basis(b)
    vpar = np.broadcast_to(vpar, B.shape)
    vperp = np.broadcast_to(vperp, B.shape)
    phase = np.broadcast_to(phase, B.shape)
    v = (vpar[:, None] * b + vperp[:, None] * (np.cos(phase)[:, None] * e1
                                                + np.sin(phase)[:, None] * e2))
    vxB = np.cross(v, Bv)
    x = Xgc - (m * gamma / Q) * vxB / (B ** 2)[:, None]
    return x, v


def cart_to_cyl(x):
    R = np.hypot(x[..., 0], x[..., 1])
    phi = np.unwrap(np.arctan2(x[..., 1], x[..., 0]), axis=0) if x.ndim > 1 else np.arctan2(x[..., 1], x[..., 0])
    return R, phi, x[..., 2]


# ---------------------------------------------------------------- analysis helpers
def zero_crossings(t, z, direction=0):
    """Linear-interpolated times where z crosses 0. direction +1 up, -1 down, 0 both.
    Returns (times, indices i such that the crossing lies in [i, i+1], frac)."""
    s = np.sign(z)
    i = np.where(s[:-1] * s[1:] < 0)[0]
    if direction > 0:
        i = i[z[i] < 0]
    elif direction < 0:
        i = i[z[i] > 0]
    frac = z[i] / (z[i] - z[i + 1])
    return t[i] + frac * (t[i + 1] - t[i]), i, frac


def interp_at(arr, i, frac):
    return arr[i] + frac * (arr[i + 1] - arr[i])


def banana_metrics(t, R, Z, R0):
    """Bounce period and banana width from a guiding-center path.

    Uses outboard (R > R0) crossings of Z = 0. Upward crossings happen on one
    leg, downward on the other; the bounce period is the spacing of upward
    crossings and the width is |R_up - R_down|.
    """
    tu, iu, fu = zero_crossings(t, Z, +1)
    td, idn, fd = zero_crossings(t, Z, -1)
    Ru = interp_at(R, iu, fu)
    Rd = interp_at(R, idn, fd)
    ku, kd = Ru > R0, Rd > R0
    tu, Ru, td, Rd = tu[ku], Ru[ku], td[kd], Rd[kd]
    tau = np.diff(tu)
    n = min(len(Ru), len(Rd))
    width = np.abs(Ru[:n] - Rd[:n])
    return dict(tau_b=float(np.mean(tau)) if len(tau) else np.nan,
                tau_b_std=float(np.std(tau)) if len(tau) > 1 else np.nan,
                n_bounces=int(len(tau)),
                width=float(np.mean(width)) if n else np.nan,
                width_std=float(np.std(width)) if n > 1 else np.nan,
                R_up=Ru, R_down=Rd, t_up=tu)


def passing_metrics(t, R, Z, R0):
    """Poloidal transit time and horizontal shift of a passing orbit centre."""
    tu, iu, fu = zero_crossings(t, Z, +1)
    td, idn, fd = zero_crossings(t, Z, -1)
    Ru, Rd = interp_at(R, iu, fu), interp_at(R, idn, fd)
    Rall = np.concatenate([Ru, Rd])
    Rout = Rall[Rall > R0]
    Rin = Rall[Rall < R0]
    # transit time: spacing of crossings at outboard side in one direction
    out_up = tu[Ru > R0]
    out_dn = td[Rd > R0]
    seq = out_up if len(out_up) >= len(out_dn) else out_dn
    tau = np.diff(seq)
    return dict(tau_t=float(np.mean(tau)) if len(tau) else np.nan,
                R_out=float(np.mean(Rout)) if len(Rout) else np.nan,
                R_in=float(np.mean(Rin)) if len(Rin) else np.nan,
                shift=float(0.5 * (np.mean(Rout) + np.mean(Rin)) - R0)
                if len(Rout) and len(Rin) else np.nan)


# ---------------------------------------------------------------- analytic theory
def gyro_frequency(Q, B, m, gamma=1.0):
    return abs(Q) * B / (gamma * m)


def boris_frequency(Omega, dt):
    """Gyrofrequency the Boris scheme actually produces."""
    return 2.0 * np.arctan(0.5 * Omega * dt) / dt


def gradB_curv_drift_vacuum(m, Q, vpar, vperp, B, R):
    """|v_d| = m (v_par^2 + v_perp^2 / 2) / (Q B R) for a 1/R vacuum field."""
    return m * (vpar ** 2 + 0.5 * vperp ** 2) / (Q * B * R)


def banana_width_pphi(tok, r, vpar0, m, Q):
    """First-order width from P_phi conservation: the two legs cross the
    outboard midplane (R = R0 + r) with v_par = +/- vpar0, so
    Q dpsi/dr * w = 2 m R vpar0 -> w = 2 q m vpar0 (R0 + r) / (Q B0 r)."""
    return 2.0 * m * (tok.R0 + r) * abs(vpar0) / (Q * tok.dpsi_dr(r))


def banana_width_scaling(tok, r, v, m, Q):
    """Order-of-magnitude estimate q rho / sqrt(eps), rho = m v / (Q B0)."""
    eps = r / tok.R0
    return tok.q_of_r(r) * m * v / (Q * tok.B0) / np.sqrt(eps)


def passing_shift_pphi(tok, r, vpar, m, Q):
    """Horizontal shift of a passing orbit centre, q m v_par / (Q B0)."""
    return tok.q_of_r(r) * m * vpar / (Q * tok.B0)


def bounce_period_elliptic(tok, r, vpar0, vperp0):
    """Large-aspect-ratio bounce period: 8 q R0 K(k^2) / (vperp0 sqrt(2 eps)),
    k^2 = vpar0^2 / (2 eps vperp0^2), launched at the outboard midplane."""
    eps = r / tok.R0
    k2 = vpar0 ** 2 / (2.0 * eps * vperp0 ** 2)
    return 8.0 * tok.q_of_r(r) * tok.R0 * ellipk(k2) / (vperp0 * np.sqrt(2.0 * eps))


def bounce_period_deep(tok, r, vperp0):
    """Deeply trapped limit: tau_b = 2 pi q R0 / (vperp sqrt(eps/2))."""
    eps = r / tok.R0
    return 2.0 * np.pi * tok.q_of_r(r) * tok.R0 / (vperp0 * np.sqrt(eps / 2.0))


def _B_on_surface(tok, r, theta):
    R = tok.R0 + r * np.cos(theta)
    q = tok.q_of_r(r)
    return tok.B0 * np.sqrt(tok.R0 ** 2 + tok.p * r ** 2 / q ** 2) / R


def bounce_period_zow(tok, r, v, mu, m):
    """Zero-orbit-width bounce period for this exact field: the particle is
    held on flux surface r and follows the field line, dl/dtheta =
    sqrt(q^2 R0^2 + r^2) (constant on a surface for this model)."""
    q = tok.q_of_r(r)
    dl = np.sqrt(q * q * tok.R0 ** 2 + r * r)
    Bb = 0.5 * m * v * v / mu                      # field at the bounce tip
    Rb = tok.B0 * np.sqrt(tok.R0 ** 2 + tok.p * r ** 2 / q ** 2) / Bb
    c = (Rb - tok.R0) / r
    if c <= -1.0:
        return np.nan                              # passing
    thb = np.arccos(np.clip(c, -1.0, 1.0))

    def vpar(th):
        return np.sqrt(np.maximum(2.0 * mu / m * (Bb - _B_on_surface(tok, r, th)), 0.0))

    # substitution theta = thb (1 - s^2) removes the 1/sqrt singularity at the tip
    def g(s):
        return 2.0 * thb * s / vpar(thb * (1.0 - s * s))

    val, _ = quad(g, 0.0, 1.0, limit=400, epsabs=0.0, epsrel=1e-10)
    return 4.0 * dl * val


def transit_period_zow(tok, r, v, mu, m):
    q = tok.q_of_r(r)
    dl = np.sqrt(q * q * tok.R0 ** 2 + r * r)

    def inv(th):
        return 1.0 / np.sqrt(v * v - 2.0 * mu * _B_on_surface(tok, r, th) / m)

    val, _ = quad(inv, 0.0, 2.0 * np.pi, limit=200)
    return dl * val


def trapped_boundary_midplane(eps):
    """Critical |v_par / v| at the outboard midplane: sqrt(2 eps / (1 + eps))."""
    return np.sqrt(2.0 * eps / (1.0 + eps))


def trapped_number_fraction_surface(eps):
    """Fraction of trapped particles for a distribution isotropic at every
    point of the flux surface and uniform in volume (weight R d theta):
    <sqrt(1 - B/Bmax)>_V with B proportional to 1/R on the surface."""
    def num(th):
        R = 1.0 + eps * np.cos(th)
        return np.sqrt(max(1.0 - (1.0 - eps) / R, 0.0)) * R

    def den(th):
        return 1.0 + eps * np.cos(th)

    return quad(num, 0, np.pi, limit=200)[0] / quad(den, 0, np.pi, limit=200)[0]


def trapped_fraction_simple(eps):
    """Neoclassical effective trapped fraction, small-eps form 1.46 sqrt(eps)."""
    return 1.46 * np.sqrt(eps)


# ---------------------------------------------------------------- ensembles
def classify_gc(tok, r, theta0, lam, E_J, m, Q, t_max, dt, chunk=None):
    """Launch guiding centers on flux surface r at poloidal angles theta0 with
    pitch lam = v_par / v (arrays) and classify each as trapped (v_par changes
    sign) or passing (poloidal angle about the axis advances by 2 pi).
    Returns int array: 1 trapped, 0 passing, -1 undecided by t_max."""
    theta0 = np.asarray(theta0, float)
    lam = np.asarray(lam, float)
    R = tok.R0 + r * np.cos(theta0)
    Z = r * np.sin(theta0)
    v = speed_from_energy(E_J, m)
    B = tok.Bmag(R, Z)
    vpar = lam * v
    mu = m * (v * v - vpar * vpar) / (2.0 * B)
    s0 = np.sign(vpar)
    s0[s0 == 0] = 1.0
    state = dict(th_prev=np.arctan2(Z, R - tok.R0), dth=np.zeros_like(R),
                 flipped=np.zeros(R.size, bool))

    def on_save(t, Rn, phin, Zn, vparn):
        th = np.arctan2(Zn, Rn - tok.R0)
        d = th - state["th_prev"]
        d = (d + np.pi) % (2 * np.pi) - np.pi
        state["dth"] += d
        state["th_prev"] = th
        state["flipped"] |= (np.sign(vparn) != s0)

    nsteps = int(np.ceil(t_max / dt))
    gc_push(tok, R, np.zeros_like(R), Z, vpar, mu, m, Q, dt, nsteps,
            save_every=1, on_save=on_save)
    out = np.full(R.size, -1, int)
    passing = np.abs(state["dth"]) >= 2 * np.pi
    out[state["flipped"]] = 1
    out[passing & ~state["flipped"]] = 0
    return out


def midplane_root_from_invariants(tok, Pphi0, E_J, mu, m, Q, sign_vpar, R_lo, R_hi,
                                  R_ref, n_scan=4000):
    """Semi-analytic midplane (Z = 0) crossing of a guiding-center orbit.

    Finds R in [R_lo, R_hi] where m v_par R b_phi - Q psi = Pphi0 with
    v_par = sign_vpar sqrt(2 (E - mu B) / m), i.e. the point that conserves
    energy, mu and P_phi exactly. Returns the root closest to R_ref (or nan)."""
    def f(R):
        B, bR, bP, bZ = tok.gc_terms(R, 0.0 * R)[:4]
        w = 2.0 * (E_J - mu * B) / m
        vpar = sign_vpar * np.sqrt(np.maximum(w, 0.0))
        val = m * vpar * R * bP - Q * tok.psi(R, 0.0 * R) - Pphi0
        return np.where(w >= 0, val, np.nan)

    Rg = np.linspace(R_lo, R_hi, n_scan)
    fv = f(Rg)
    ok = np.isfinite(fv[:-1]) & np.isfinite(fv[1:]) & (np.sign(fv[:-1]) != np.sign(fv[1:]))
    idx = np.where(ok)[0]
    if len(idx) == 0:
        return np.nan
    roots = [brentq(lambda R: float(f(np.array(R))), Rg[i], Rg[i + 1], xtol=1e-12)
             for i in idx]
    roots = np.array(roots)
    return float(roots[np.argmin(np.abs(roots - R_ref))])
