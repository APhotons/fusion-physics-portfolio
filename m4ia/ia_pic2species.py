"""ia_pic2species.py: 1D electrostatic PIC with mobile electrons AND ions.

Extends Module 4's pic1d.py (same CIC deposit/gather, FFT Poisson solve,
leapfrog kick-drift) from one mobile species on a fixed ion background to
any number of mobile species.

Units (as in Module 4): omega_pe = 1, eps0 = 1, electron q/m = -1,
electron temperature Te = 1 (vte = 1), lengths in lambda_De.
Ions: charge +1, mass M = mi/me (q/m = +1/M), mean density 1, so
omega_pi = 1/sqrt(M); temperature Ti = Te/tau, vti = sqrt(Ti/M).

Each species carries macroparticle charge q_s = Z_s * L / N_s so that its
mean charge density is Z_s * n0 with n0 = 1.  Total charge is zero.
"""
from __future__ import annotations

import numpy as np
from pic1d import (van_der_corput, uniform_positions, maxwellian_velocities,
                   perturb_positions)


def load_halton(n, L, vth, vbase, alpha=0.0, mode=1):
    """Halton quiet start: positions from the base-2 van der Corput
    sequence, velocities from the inverse normal CDF of a base-`vbase`
    sequence (3 for electrons, 5 for ions).  Unlike the ordered-lattice
    start, nearby particles do not share nearly equal velocities, so the
    plasma is not a set of many cold beams (the multibeam instability of
    Gitomer and Adam, 1976)."""
    from scipy.special import ndtri
    x = L * van_der_corput(n, 2)
    v = vth * ndtri(van_der_corput(n, vbase))
    if alpha:
        x = perturb_positions(x, L, [(mode, alpha, 0.0)])
    return x, v


def load_species(n, L, vth, alpha=0.0, mode=1, quiet=True, rng=None):
    """Quiet-start Maxwellian with density 1 + alpha cos(2 pi mode x / L).

    Positions: evenly spaced lattice, then the exact inverse-CDF
    displacement of Module 4.  Velocities: inverse normal CDF of a
    bit-reversed sequence (quiet) or random normals.
    """
    x = uniform_positions(n, L, quiet, rng)
    v = maxwellian_velocities(n, vth, quiet, rng)
    if alpha:
        x = perturb_positions(x, L, [(mode, alpha, 0.0)])
    return x, v


class Species:
    def __init__(self, name, x, v, charge, qm, L):
        self.name = name
        self.x = np.mod(np.asarray(x, float), L)
        self.v = np.asarray(v, float)
        self.N = len(x)
        self.qm = float(qm)
        self.q = charge * L / self.N      # macroparticle charge
        self.m = self.q / self.qm         # macroparticle mass


class PIC2S:
    """Multi-species 1D electrostatic PIC (CIC, spectral Poisson)."""

    def __init__(self, L, Nx, species, dt, shape_correction=0):
        self.L, self.Nx = float(L), int(Nx)
        self.dx = self.L / self.Nx
        self.dt = float(dt)
        self.sp = list(species)
        self.t = 0.0
        k = 2 * np.pi * np.fft.rfftfreq(self.Nx, self.dx)
        self.k = k
        S = np.sinc(k * self.dx / (2 * np.pi)) ** 2
        corr = np.ones_like(k)
        if shape_correction:
            lowk = k <= 0.5 * k[-1]
            corr[lowk] = S[lowk] ** (-int(shape_correction))
        G = np.zeros_like(k, dtype=complex)
        G[1:] = -1j / k[1:] * corr[1:]          # E_k = G rho_k
        if self.Nx % 2 == 0:
            G[-1] = 0.0
        self.G = G

    def _weights(self, x):
        xg = x / self.dx
        i = np.floor(xg).astype(np.int64)
        f = xg - i
        i %= self.Nx
        ip = i + 1
        ip[ip == self.Nx] = 0
        return i, ip, f

    def _deposit(self, s, w):
        i, ip, f = w
        return (np.bincount(i, weights=1.0 - f, minlength=self.Nx)
                + np.bincount(ip, weights=f, minlength=self.Nx)) * (
                    s.q / self.dx)

    def fields(self):
        ws = [self._weights(s.x) for s in self.sp]
        rhos = [self._deposit(s, w) for s, w in zip(self.sp, ws)]
        rho = np.sum(rhos, axis=0)
        Ek = self.G * np.fft.rfft(rho)
        E = np.fft.irfft(Ek, self.Nx)
        Eps = [E[i] * (1.0 - f) + E[ip] * f for (i, ip, f) in ws]
        return E, Ek, Eps, rhos

    def run(self, t_end, mode=1, every=1, progress=0):
        """Advance to t_end.  Every `every` steps record: time, field energy,
        kinetic energy of each species, total momentum, complex Fourier
        amplitude 2*X_hat[mode] of E and of each species' density
        (density normalized so the mean is 1 for every species)."""
        dt = self.dt
        nsteps = int(round(t_end / dt))
        nrec = nsteps // every + 1
        ns = len(self.sp)
        tt = np.zeros(nrec)
        WE = np.zeros(nrec)
        KE = np.zeros((nrec, ns))
        P = np.zeros(nrec)
        Emode = np.zeros(nrec, complex)
        nmode = np.zeros((nrec, ns), complex)
        E, Ek, Eps, rhos = self.fields()
        vh = [s.v - 0.5 * dt * s.qm * Ep for s, Ep in zip(self.sp, Eps)]
        r = 0
        for n in range(nsteps + 1):
            vnew = [a + dt * s.qm * Ep for a, s, Ep in zip(vh, self.sp, Eps)]
            if n % every == 0:
                tt[r] = self.t
                WE[r] = 0.5 * np.sum(E * E) * self.dx
                for j, s in enumerate(self.sp):
                    KE[r, j] = 0.25 * s.m * (np.sum(vh[j] ** 2)
                                             + np.sum(vnew[j] ** 2))
                    nmode[r, j] = 2.0 * np.fft.rfft(rhos[j])[mode] / (
                        self.Nx * (s.q * s.N / self.L))
                P[r] = sum(0.5 * s.m * np.sum(a + b)
                           for s, a, b in zip(self.sp, vh, vnew))
                Emode[r] = 2.0 * Ek[mode] / self.Nx
                r += 1
            if n == nsteps:
                for s, a, b in zip(self.sp, vh, vnew):
                    s.v = 0.5 * (a + b)
                break
            for s, a in zip(self.sp, vnew):
                s.x += dt * a
                np.mod(s.x, self.L, out=s.x)
            vh = vnew
            self.t = (n + 1) * dt
            E, Ek, Eps, rhos = self.fields()
            if progress and n % progress == 0:
                print(f"    step {n}/{nsteps}", flush=True)
        return dict(t=tt[:r], WE=WE[:r], KE=KE[:r], P=P[:r],
                    Emode=Emode[:r], nmode=nmode[:r],
                    names=[s.name for s in self.sp])


# ---------------------------------------------------------------------------
# Fitting a damped standing wave
# ---------------------------------------------------------------------------
def fit_damped_cos(t, y, t0, t1):
    """Fit y(t) = A exp(gamma t) cos(omega t + phi) + c on [t0, t1].

    Initial guess with no theory input: zero crossings give omega
    (half-period spacing) and the log of |y| at the extrema between
    crossings gives gamma.  Residuals are divided by the fitted envelope
    so late, small cycles count as much as early ones.  Returns a dict
    with gamma, omega, their standard errors and the guess values.
    """
    from scipy.optimize import least_squares
    m = (t >= t0) & (t <= t1)
    tw, yw = t[m] - t0, y[m]          # shift time and scale amplitude to
    scale = np.max(np.abs(yw))        # keep the optimizer well conditioned
    yw = yw / scale
    zc = np.where(np.sign(yw[1:]) != np.sign(yw[:-1]))[0]
    tz = tw[zc] - yw[zc] * (tw[zc + 1] - tw[zc]) / (yw[zc + 1] - yw[zc])
    w0 = np.pi / np.mean(np.diff(tz)) if len(tz) > 1 else 2 * np.pi / (t1 - t0)
    ext_t, ext_y = [], []
    for a, b in zip(zc[:-1], zc[1:]):
        j = a + 1 + int(np.argmax(np.abs(yw[a + 1:b + 1])))
        ext_t.append(tw[j])
        ext_y.append(abs(yw[j]))
    if len(ext_t) >= 2:
        sl = np.polyfit(ext_t, np.log(ext_y), 1)
        g0, lnA0 = sl[0], sl[1]
    else:
        g0, lnA0 = 0.0, np.log(np.abs(yw).max())
    ph0 = (np.pi / 2 - w0 * tz[0]) if len(tz) else 0.0
    if len(tz) and yw[zc[0] + 1] > 0:
        ph0 += np.pi

    def model(p, tt):
        lnA, g, w, ph, c = p
        return np.exp(lnA + g * tt) * np.cos(w * tt + ph) + c

    def resid(p):
        return (model(p, tw) - yw) / np.exp(p[0] + p[1] * tw)

    best = None
    for dph in (0.0, 0.4, -0.4, np.pi):
        try:
            r = least_squares(resid, [lnA0, g0, w0, ph0 + dph, 0.0],
                              xtol=1e-14, ftol=1e-14, gtol=1e-14)
        except ValueError:
            continue
        if best is None or r.cost < best.cost:
            best = r
    lnA, g, w, ph, c = best.x
    # back to unshifted, unscaled variables
    lnA = lnA + np.log(scale) - g * t0
    ph = ph - w * t0
    c = c * scale
    J = best.jac
    dof = max(1, len(tw) - 5)
    s2 = 2 * best.cost / dof
    try:
        err = np.sqrt(np.diag(np.linalg.inv(J.T @ J) * s2))
    except np.linalg.LinAlgError:
        err = np.full(5, np.nan)
    return dict(gamma=g, omega=abs(w), gamma_err=err[1], omega_err=err[2],
                gamma_guess=g0, omega_guess=w0, lnA=lnA, phase=ph, offset=c,
                t0=t0, t1=t1, n_zero_crossings=int(len(tz)),
                rms_rel_resid=float(np.sqrt(np.mean(best.fun ** 2))))
