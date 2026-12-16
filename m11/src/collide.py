"""collide.py: Monte Carlo pitch-angle scattering on top of the Module 3
guiding-center pusher (Module 11 of the fusion portfolio).

Physics
  Lorentz (pure pitch-angle scattering) operator, Boozer and Kuo-Petravic 1981:
      lambda -> lambda (1 - nu dt) + s sqrt((1 - lambda^2) nu dt),  s = +-1
  with lambda = v_par / v. Speed v is held fixed, so the kinetic energy
  E = m v_par^2 / 2 + mu B is unchanged by the kick: we rebuild
  v_par = lambda v and mu = m v^2 (1 - lambda^2) / (2 B) at the same point.
  Steps alternate: one RK4 guiding-center step (Module 3 gc_rhs), then one
  collision kick with the same dt (operator splitting).

Field: Module 3 analytic circular tokamak, R0 1.7 m, a 0.5 m, B0 2 T,
q = 1 + 2 (r/a)^2 (1 on axis, 3 at the edge).
"""
from __future__ import annotations

import numpy as np

import orbits as ob

TOK = ob.Tokamak(R0=1.7, a=0.5, B0=2.0, q0=1.0, qa=3.0, name="M11 circular, q 1 to 3")
M, QC = ob.SPECIES["deuteron"]


def lorentz_kick(lam, nu_dt, rng):
    """One Boozer / Kuo-Petravic pitch-angle kick. Reflects at |lambda| = 1."""
    s = rng.choice(np.array([-1.0, 1.0]), size=lam.shape)
    lam = lam * (1.0 - nu_dt) + s * np.sqrt(np.maximum(1.0 - lam * lam, 0.0) * nu_dt)
    lam = np.where(lam > 1.0, 2.0 - lam, lam)
    lam = np.where(lam < -1.0, -2.0 - lam, lam)
    return lam


def collide_gc(tok, R, Z, vpar, mu, v, nu_dt, rng):
    """Apply the kick to guiding-center variables at fixed position and speed."""
    B = tok.Bmag(R, Z)
    lam = np.clip(vpar / v, -1.0, 1.0)
    lam = lorentz_kick(lam, nu_dt, rng)
    vpar = lam * v
    mu = M * v * v * (1.0 - lam * lam) / (2.0 * B)
    return vpar, mu


def energy(tok, R, Z, vpar, mu):
    return 0.5 * M * vpar ** 2 + mu * tok.Bmag(R, Z)


def r_of_psi(tok, psi):
    """Invert psi(r) = B0 a^2 / (2 dq) ln(q / q0) for r (any psi, may exceed edge)."""
    q = tok.q0 * np.exp(psi * 2.0 * tok.dq / (tok.B0 * tok.a ** 2))
    return tok.a * np.sqrt(np.maximum(q - tok.q0, 0.0) / tok.dq)


def canonical_r(tok, R, Z, vpar):
    """Minor radius of psi* = -P_phi / Q = psi - m v_par R b_phi / Q.
    Constant along a collisionless orbit, so it moves only by collisions."""
    B, bR, bP, bZ = tok.gc_terms(R, Z)[:4]
    psis = tok.psi(R, Z) - M * vpar * R * bP / QC
    return r_of_psi(tok, psis)


def run(nu, E_keV=1.0, r0=0.25, N=1000, dt=5e-7, T=1e-3, nsave=200, seed=0,
        collide=True):
    """Launch N deuterons on the surface r = r0 (uniform poloidal angle,
    isotropic pitch) and push with collisions. Returns saved r and r*."""
    tok = TOK
    rng = np.random.default_rng(seed)
    v = ob.speed_from_energy(E_keV * ob.KEV, M)
    th = rng.uniform(0, 2 * np.pi, N)
    lam = rng.uniform(-1, 1, N)
    R = tok.R0 + r0 * np.cos(th)
    Z = r0 * np.sin(th)
    B = tok.Bmag(R, Z)
    vpar = lam * v
    mu = M * v * v * (1 - lam ** 2) / (2 * B)
    nsteps = int(np.ceil(T / dt))
    every = max(1, nsteps // nsave)
    ts, rs, rss, lams, Es = [], [], [], [], []
    E0 = energy(tok, R, Z, vpar, mu)

    def save(t):
        ts.append(t)
        rs.append(np.hypot(R - tok.R0, Z))
        rss.append(canonical_r(tok, R, Z, vpar))
        Bl = tok.Bmag(R, Z)
        lams.append(vpar / np.sqrt(vpar ** 2 + 2 * mu * Bl / M))
        Es.append(energy(tok, R, Z, vpar, mu) / E0 - 1.0)

    save(0.0)
    h = dt
    rhs = ob.gc_rhs
    for n in range(nsteps):
        k1 = rhs(tok, R, Z, vpar, mu, M, QC)
        k2 = rhs(tok, R + 0.5 * h * k1[0], Z + 0.5 * h * k1[2], vpar + 0.5 * h * k1[3], mu, M, QC)
        k3 = rhs(tok, R + 0.5 * h * k2[0], Z + 0.5 * h * k2[2], vpar + 0.5 * h * k2[3], mu, M, QC)
        k4 = rhs(tok, R + h * k3[0], Z + h * k3[2], vpar + h * k3[3], mu, M, QC)
        w = h / 6.0
        R = R + w * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        Z = Z + w * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        vpar = vpar + w * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        if collide and nu > 0:
            vpar, mu = collide_gc(tok, R, Z, vpar, mu, v, nu * dt, rng)
        if (n + 1) % every == 0:
            save((n + 1) * dt)
    return dict(t=np.array(ts), r=np.array(rs), rstar=np.array(rss),
                lam=np.array(lams), dE=np.array(Es), v=v, nu=nu, dt=dt, N=N)


def fit_D(t, x, t_lo, t_hi, nboot=200, seed=1):
    """D = (1/2) d Var(x - x0)/dt from a least-squares line over [t_lo, t_hi].
    Error from bootstrap over particles."""
    d = x - x[0]
    sel = (t >= t_lo) & (t <= t_hi)

    def slope(idx):
        var = d[:, idx].var(axis=1)
        p = np.polyfit(t[sel], var[sel], 1)
        return 0.5 * p[0]

    N = x.shape[1]
    D = slope(np.arange(N))
    rng = np.random.default_rng(seed)
    bs = [slope(rng.integers(0, N, N)) for _ in range(nboot)]
    return D, float(np.std(bs))
