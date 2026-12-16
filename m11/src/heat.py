"""heat.py: Module 11 extension. Full test-particle Monte Carlo collision operator
(pitch-angle scattering plus energy scattering against a Maxwellian background of
the same species) on top of the Module 3 / Module 11 guiding-centre pusher, and
the energy-weighted displacement diagnostics used to measure the ion heat
diffusivity chi_i.

Operator (Boozer and Kuo-Petravic 1981 form, Helander and Sigmar rate conventions)
  x = v / v_T, v_T = sqrt(2 T / m), E = T x^2, nuhat = background reference rate
  G(x)   = [erf(x) - x erf'(x)] / (2 x^2)        (Chandrasekhar function)
  nu_D   = nuhat [erf(x) - G(x)] / x^3            (pitch-angle scattering)
  nu_par = 2 nuhat G(x) / x^3                     (<(dv_par)^2>/dt = nu_par v^2)
  nu_E   = x^2 nu_par = 2 nuhat G(x) / x          (energy scattering rate)
  pitch : lam -> lam (1 - nu_D dt) + s1 sqrt((1 - lam^2) nu_D dt)
  energy: E -> E - 2 nu_E dt [E - (3/2 + E dln(nu_E)/dE) T] + 2 s2 sqrt(T E nu_E dt)
          which for this nu_E simplifies to
          E -> E - 2 nu_E dt T [x^2 - x erf'(x) / (2 G)] + 2 s2 sqrt(T E nu_E dt)
  s1, s2 = +-1 at random. Negative E is reflected (E -> |E|). The drift is fixed by
  detailed balance from the energy diffusion 4 T E nu_E, so a Maxwellian at T is the
  stationary state of the continuous process. If nu_D dt > 0.25 for a slow marker the
  pitch is redrawn uniformly (fully isotropised within the step; about 1% of markers).
"""
from __future__ import annotations

import numpy as np
from scipy.special import erf

import collide as c
import orbits as ob

SQPI = np.sqrt(np.pi)


def chandra_G(x):
    x = np.asarray(x, float)
    xs = np.maximum(x, 1e-8)
    g = (erf(xs) - xs * 2.0 / SQPI * np.exp(-xs * xs)) / (2.0 * xs * xs)
    small = x < 1e-3
    return np.where(small, 2.0 * xs / (3.0 * SQPI), g)


def rates(x, nuhat):
    x = np.maximum(np.asarray(x, float), 1e-8)
    G = chandra_G(x)
    nuD = nuhat * (erf(x) - G) / x ** 3
    nuE = 2.0 * nuhat * G / x
    return nuD, nuE, G


def kick(lam, E, T, nuhat, dt, rng, energy=True, pitch=True):
    """One combined pitch + energy kick. E and T in the same units. Returns lam, E."""
    x = np.sqrt(np.maximum(E, 0.0) / T)
    nuD, nuE, G = rates(x, nuhat)
    if pitch:
        a = nuD * dt
        s = rng.integers(0, 2, lam.shape) * 2.0 - 1.0
        new = lam * (1.0 - a) + s * np.sqrt(np.maximum(1.0 - lam * lam, 0.0) * np.minimum(a, 1.0))
        new = np.where(new > 1.0, 2.0 - new, new)
        new = np.where(new < -1.0, -2.0 - new, new)
        big = a > 0.25
        if big.any():
            new[big] = rng.uniform(-1.0, 1.0, int(big.sum()))
        lam = np.clip(new, -1.0, 1.0)
    if energy:
        xs = np.maximum(x, 1e-8)
        drift = -2.0 * nuE * dt * T * (xs * xs - xs * (2.0 / SQPI) * np.exp(-xs * xs) / (2.0 * G))
        s2 = rng.integers(0, 2, E.shape) * 2.0 - 1.0
        E = np.abs(E + drift + 2.0 * s2 * np.sqrt(T * np.maximum(E, 0.0) * nuE * dt))
    return lam, E


# ---------------------------------------------------------------- collisionality
def tau_i_over_nuhat():
    """Hinton-Hazeltine ion collision time tau_i = 3 sqrt(m) T^1.5 (4 pi eps0)^2 /
    (4 sqrt(pi) n e^4 lnL). In units of nuhat = n e^4 lnL / (4 pi eps0^2 m^2 v_T^3):
    1 / tau_i = (2^1.5 / (3 sqrt(pi))) nuhat = 0.532 nuhat."""
    return 3.0 * SQPI / 2 ** 1.5


def nuhat_from_nustar(nustar, tok, r0, vT):
    """nu*_i = sqrt(m/T) q R / (tau_i eps^1.5) = sqrt(2) q R / (tau_i v_T eps^1.5),
    the Hinton-Hazeltine / Chang-Hinton definition (as coded in XGC's CH routine)."""
    eps = r0 / tok.R0
    q = float(tok.q_of_r(r0))
    inv_tau = nustar * eps ** 1.5 * vT / (np.sqrt(2.0) * q * tok.R0)
    return inv_tau * tau_i_over_nuhat()


def chang_hinton_chi(nustar, tok, r0, vT, ntheta=2000):
    """Chang-Hinton (1982) ion heat diffusivity, alpha = 0 (no impurities):
    chi = sqrt(eps) rho_th^2 / tau_i * { (0.66 + 1.88 sqrt(eps) - 1.54 eps) /
          (1 + 1.03 sqrt(nu*) + 0.31 nu*) <B0^2/B^2>
          + 0.59 nu* eps / (1 + 0.74 nu* eps^1.5) (<B0^2/B^2> - 1/<B^2/B0^2>) }
    rho_th = v_T / Omega_theta, Omega_theta = e B_theta / m, B_theta = B0 r / (q R0)."""
    eps = r0 / tok.R0
    q = float(tok.q_of_r(r0))
    Om0 = c.QC * tok.B0 / c.M
    rho = vT / Om0
    rho_th = q * rho / eps
    nuhat = nuhat_from_nustar(nustar, tok, r0, vT)
    inv_tau = nuhat / tau_i_over_nuhat()
    th = np.linspace(0, 2 * np.pi, ntheta, endpoint=False)
    R = tok.R0 + r0 * np.cos(th)
    Z = r0 * np.sin(th)
    B = tok.Bmag(R, Z)
    w = R / R.sum()                      # volume (Jacobian ~ R) flux-surface average
    Bax = tok.B0                         # field on the magnetic axis
    f1 = float((w * (Bax / B) ** 2).sum())
    f2 = 1.0 / float((w * (B / Bax) ** 2).sum())
    ns = np.asarray(nustar, float)
    K_b = (0.66 + 1.88 * np.sqrt(eps) - 1.54 * eps) / (1 + 1.03 * np.sqrt(ns) + 0.31 * ns) * f1
    K_ps = 0.59 * ns * eps / (1 + 0.74 * ns * eps ** 1.5) * (f1 - f2)
    pref = np.sqrt(eps) * rho_th ** 2 * inv_tau
    return pref * (K_b + K_ps), dict(eps=eps, q=q, rho=rho, rho_theta=rho_th, f1=f1, f2=f2,
                                     inv_tau_i=inv_tau, nuhat=nuhat)


# ---------------------------------------------------------------- transport run
def run_heat(nustar, T_keV=0.01, r0=0.25, N=4000, seed=0, energy=True, nsave=200,
             nu_dt_max=0.02, orbit_dt=None, T_run=None, return_raw=False):
    """Maxwellian deuterons (temperature T) launched on r = r0, uniform poloidal angle,
    isotropic pitch, pushed by RK4 guiding-centre steps with combined collisions.
    Each orbit step of length dt is followed by n_c collision substeps of dt/n_c with
    nuhat dt/n_c <= nu_dt_max. Tracks
      X1 = r*(t) - r*(0)                         (particle displacement)
      Xh = sum over substeps of w_mid dr*,  w = x^2 - 5/2 (midpoint of before/after)
      Xg = sum over orbit steps of w dr, r the geometric minor radius (w is constant
           during an orbit step because the drift motion conserves energy)
    Xg and r converge to their diffusive slopes much faster than the r* versions, because
    r* carries a bounded but slowly decorrelating v_par term (see writeup_heat.md).
    energy=False freezes each marker's speed (pitch-angle only, rate nu_D(x))."""
    tok = c.TOK
    rng = np.random.default_rng(seed)
    T = T_keV * ob.KEV
    vT = np.sqrt(2.0 * T / c.M)
    nuhat = nuhat_from_nustar(nustar, tok, r0, vT)
    q = float(tok.q_of_r(r0))
    sc = ob.speed_from_energy(ob.KEV, c.M) / vT
    if orbit_dt is None:
        orbit_dt = min(5e-7 * sc, 0.3 / nuhat)
    n_c = int(np.ceil(orbit_dt * nuhat / nu_dt_max))
    dtc = orbit_dt / n_c
    tau_ps = 3.0 * nuhat * (q * tok.R0 / vT) ** 2
    if T_run is None:
        T_run = max(8.0 / nuhat, 8.0 * tau_ps, 1.5e-3 * sc)
    nsteps = int(np.ceil(T_run / orbit_dt))
    every = max(1, nsteps // nsave)

    th = rng.uniform(0, 2 * np.pi, N)
    lam = rng.uniform(-1, 1, N)
    E = rng.gamma(1.5, 1.0, N) * T       # Maxwellian energies
    R = tok.R0 + r0 * np.cos(th)
    Z = r0 * np.sin(th)

    def rebuild(R, Z, lam, E):
        B = tok.Bmag(R, Z)
        v = np.sqrt(2.0 * E / c.M)
        return lam * v, c.M * v * v * (1 - lam * lam) / (2.0 * B), B

    vpar, mu, B = rebuild(R, Z, lam, E)
    rs0 = c.canonical_r(tok, R, Z, vpar)
    Xh = np.zeros(N)
    Xg = np.zeros(N)                      # sum of w dr over orbit steps (geometric radius)
    rg_old = np.hypot(R - tok.R0, Z)
    ts, X1s, Xhs, Xgs, Es, rs = [0.0], [np.zeros(N)], [np.zeros(N)], [np.zeros(N)], [E / T], [rg_old.copy()]
    rhs = ob.gc_rhs
    h = orbit_dt
    dEmax = 0.0
    for n in range(nsteps):
        k1 = rhs(tok, R, Z, vpar, mu, c.M, c.QC)
        k2 = rhs(tok, R + 0.5 * h * k1[0], Z + 0.5 * h * k1[2], vpar + 0.5 * h * k1[3], mu, c.M, c.QC)
        k3 = rhs(tok, R + 0.5 * h * k2[0], Z + 0.5 * h * k2[2], vpar + 0.5 * h * k2[3], mu, c.M, c.QC)
        k4 = rhs(tok, R + h * k3[0], Z + h * k3[2], vpar + h * k3[3], mu, c.M, c.QC)
        w6 = h / 6.0
        R = R + w6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        Z = Z + w6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        vpar = vpar + w6 * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        rg_new = np.hypot(R - tok.R0, Z)
        Xg += (E / T - 2.5) * (rg_new - rg_old)   # energy is constant during the orbit step
        rg_old = rg_new
        # collisions at fixed position
        Bm, bR, bP, bZ = tok.gc_terms(R, Z)[:4]
        psi = tok.psi(R, Z)
        cfac = c.M * R * bP / c.QC
        Enow = 0.5 * c.M * vpar ** 2 + mu * Bm
        if n % 50 == 0:
            dEmax = max(dEmax, float(np.abs(Enow / E - 1).max()))
        E = Enow
        v = np.sqrt(2.0 * E / c.M)
        lam = np.clip(vpar / v, -1, 1)
        rs_old = c.r_of_psi(tok, psi - cfac * vpar)
        for _ in range(n_c):
            w_old = E / T - 2.5
            lam, E = kick(lam, E, T, nuhat, dtc, rng, energy=energy)
            vpar = lam * np.sqrt(2.0 * E / c.M)
            rs_new = c.r_of_psi(tok, psi - cfac * vpar)
            Xh += 0.5 * (w_old + E / T - 2.5) * (rs_new - rs_old)
            rs_old = rs_new
        mu = E * (1 - lam * lam) / Bm
        if (n + 1) % every == 0:
            ts.append((n + 1) * h)
            X1s.append(rs_old - rs0)
            Xhs.append(Xh.copy())
            Xgs.append(Xg.copy())
            Es.append(E / T)
            rs.append(np.hypot(R - tok.R0, Z))
    out = dict(t=np.array(ts), X1=np.array(X1s), Xh=np.array(Xhs), Xg=np.array(Xgs), Eo=np.array(Es), r=np.array(rs),
               nuhat=nuhat, vT=vT, dt=h, n_c=n_c, T_run=T_run, nsteps=nsteps, rk4_dE_max=dEmax,
               tau_ps=tau_ps)
    return out


def fit_cov(t, A, B, t_lo, t_hi, nboot=200, seed=1):
    """0.5 d/dt Cov(A, B) (time-centred line fit over [t_lo, t_hi]); bootstrap error."""
    sel = (t >= t_lo) & (t <= t_hi)

    def slope(idx):
        a = A[idx]; b = B[idx]                 # (particles, times)
        cv = (a * b).mean(0) - a.mean(0) * b.mean(0)
        return 0.5 * np.polyfit(t[sel], cv[sel], 1)[0]

    N = A.shape[1]
    val = slope(np.arange(N))
    rng = np.random.default_rng(seed)
    bs = [slope(rng.integers(0, N, N)) for _ in range(nboot)]
    return float(val), float(np.std(bs))
