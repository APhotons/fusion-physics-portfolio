"""pic1d.py: a small 1D electrostatic particle-in-cell (PIC) library.

Physics model
-------------
* One mobile species (electrons) on a periodic domain [0, L), plus a fixed,
  uniform neutralizing ion background.
* Normalized units: time in 1/omega_p, eps0 = 1, |q/m| = 1, electron q/m = -1.
  The total electron plasma frequency is omega_p = 1 by construction
  (n0 * q^2 / (eps0 * m) = 1).
* Lengths are in units of (velocity unit)/omega_p.  For a Maxwellian plasma
  with thermal speed vth = 1 this is the Debye length lambda_D.  For cold
  beams with speed v0 = 1 it is v0/omega_p.
* Cloud-in-cell (CIC, linear) charge deposition and field gather, FFT
  Poisson solve, leapfrog (kick-drift) particle push.

GPU swap
--------
Set the environment variable PIC_BACKEND=cupy before importing this module
to run the particle arrays and FFTs on an NVIDIA GPU with CuPy.  All array
math goes through the module-level name ``xp``; particle loading is done on
the CPU with NumPy and copied over once.
"""
from __future__ import annotations

import os
import numpy as np
from scipy.special import ndtri

_BACKEND = os.environ.get("PIC_BACKEND", "numpy").lower()
if _BACKEND == "cupy":  # pragma: no cover (needs a GPU)
    import cupy as xp
else:
    xp = np


def to_numpy(a):
    """Return a NumPy copy of an array that may live on the GPU."""
    return a.get() if hasattr(a, "get") else np.asarray(a)


# ---------------------------------------------------------------------------
# Particle loading
# ---------------------------------------------------------------------------
def van_der_corput(n: int, base: int = 2, start: int = 1) -> np.ndarray:
    """Bit-reversed (base-2 by default) low-discrepancy sequence in (0, 1).

    Starting at index 1 avoids u = 0, which would map to v = -infinity
    through the inverse normal CDF.
    """
    idx = np.arange(start, start + n, dtype=np.int64)
    out = np.zeros(n)
    denom = 1.0
    while np.any(idx > 0):
        denom *= base
        idx, rem = np.divmod(idx, base)
        out += rem / denom
    return out


def maxwellian_velocities(n, vth, quiet=False, rng=None):
    """Velocities from a Maxwellian with standard deviation vth.

    quiet=True uses the inverse normal CDF applied to a bit-reversed
    sequence, so the sample is nearly exact and spread evenly over the
    distribution; quiet=False uses ordinary random sampling.
    """
    if vth == 0:
        return np.zeros(n)
    if quiet:
        return vth * ndtri(van_der_corput(n))
    rng = np.random.default_rng() if rng is None else rng
    return vth * rng.standard_normal(n)


def uniform_positions(n, L, quiet=False, rng=None):
    """Evenly spaced (quiet) or uniformly random positions on [0, L)."""
    if quiet:
        return (np.arange(n) + 0.5) * (L / n)
    rng = np.random.default_rng() if rng is None else rng
    return rng.uniform(0.0, L, n)


def perturb_positions(x, L, modes, iters=30):
    """Map uniformly loaded positions to a density 1 + sum_j a_j cos(k_j x + phi_j).

    ``modes`` is a list of (mode_number, amplitude, phase).  The map is the
    exact inverse of the cumulative distribution, solved with Newton steps,
    so it stays correct for large amplitudes (needs sum |a_j| < 1).
    """
    x0 = np.asarray(x, dtype=float)
    xn = x0.copy()
    ks = [(2 * np.pi * m / L, a, ph) for m, a, ph in modes]
    for _ in range(iters):
        g = xn - x0
        dg = np.ones_like(xn)
        for k, a, ph in ks:
            g += (a / k) * (np.sin(k * xn + ph) - np.sin(ph))
            dg += a * np.cos(k * xn + ph)
        step = g / dg
        xn -= step
        if np.max(np.abs(step)) < 1e-14 * L:
            break
    return np.mod(xn, L)


def load_two_stream(n, L, v0, vt=0.0, quiet=True, rng=None, seed_modes=()):
    """Two counter-streaming beams (n/2 particles each) at +v0 and -v0.

    Each beam has Maxwellian spread vt.  In the quiet start the two beams are
    interleaved on an ordered lattice and each beam's thermal velocities come
    from its own bit-reversed sequence.
    """
    assert n % 2 == 0
    rng = np.random.default_rng() if rng is None else rng
    x = uniform_positions(n, L, quiet, rng)
    sign = np.where(np.arange(n) % 2 == 0, 1.0, -1.0)
    if quiet:
        th = np.empty(n)
        th[0::2] = maxwellian_velocities(n // 2, vt, True)
        th[1::2] = maxwellian_velocities(n // 2, vt, True)
    else:
        th = maxwellian_velocities(n, vt, False, rng)
    v = sign * v0 + th
    if seed_modes:
        x = perturb_positions(x, L, seed_modes)
    return x, v


def load_maxwellian(n, L, vth=1.0, quiet=True, rng=None, modes=()):
    """Single Maxwellian plasma with optional density perturbation modes."""
    rng = np.random.default_rng() if rng is None else rng
    x = uniform_positions(n, L, quiet, rng)
    v = maxwellian_velocities(n, vth, quiet, rng)
    if modes:
        x = perturb_positions(x, L, modes)
    return x, v


# ---------------------------------------------------------------------------
# The PIC solver
# ---------------------------------------------------------------------------
class PIC1D:
    """1D electrostatic PIC with CIC weighting and an FFT Poisson solver.

    Parameters
    ----------
    L, Nx : domain length and number of grid cells.
    x, v : initial particle positions and velocities (velocity at t = 0).
    dt : time step in 1/omega_p.
    shape_correction : 0 (none), 1 or 2.  Divides the Green's function by
        S(k)^p with S(k) = sinc^2(k dx / 2), the CIC shape factor.  p = 2
        removes the smoothing from both deposit and gather at long
        wavelengths (it amplifies short-wavelength noise, so the k > k_max/2
        part is left uncorrected).
    solver : "spectral" (exact k) or "fd" (second-order finite-difference
        Laplacian and centered gradient).
    """

    def __init__(self, L, Nx, x, v, dt, qm=-1.0, shape_correction=0,
                 solver="spectral"):
        self.L = float(L)
        self.Nx = int(Nx)
        self.dx = self.L / self.Nx
        self.dt = float(dt)
        self.qm = float(qm)
        self.N = len(x)
        # electron charge per macroparticle so the mean electron charge
        # density is -1 (ions +1): then omega_p^2 = n q^2/m = 1.
        self.q = -self.L / self.N
        self.m = self.q / self.qm
        self.x = xp.asarray(np.mod(x, L), dtype=xp.float64)
        self.v = xp.asarray(v, dtype=xp.float64)
        self.t = 0.0

        k = 2 * np.pi * np.fft.rfftfreq(self.Nx, self.dx)
        self.k = k
        if solver == "spectral":
            K2 = k ** 2
            Kgrad = k.copy()
        elif solver == "fd":
            K2 = (2 * np.sin(k * self.dx / 2) / self.dx) ** 2
            Kgrad = np.sin(k * self.dx) / self.dx
        else:
            raise ValueError(solver)
        S = np.sinc(k * self.dx / (2 * np.pi)) ** 2  # CIC shape factor
        corr = np.ones_like(k)
        if shape_correction:
            lowk = k <= 0.5 * k[-1]
            corr[lowk] = S[lowk] ** (-int(shape_correction))
        G = np.zeros_like(k, dtype=complex)
        G[1:] = -1j * Kgrad[1:] / K2[1:] * corr[1:]   # E_k = G * rho_k
        if self.Nx % 2 == 0:
            G[-1] = 0.0                                 # drop Nyquist mode
        self.G = xp.asarray(G)
        self.S = S

    # -- grid operations ---------------------------------------------------
    def _weights(self, x):
        xg = x / self.dx
        i = xp.floor(xg).astype(xp.int64)
        f = xg - i
        i %= self.Nx
        ip = i + 1
        ip[ip == self.Nx] = 0
        return i, ip, f

    def deposit(self, i, ip, f):
        """CIC charge density on the grid (electrons plus ion background)."""
        rho = (xp.bincount(i, weights=1.0 - f, minlength=self.Nx)
               + xp.bincount(ip, weights=f, minlength=self.Nx))
        return rho * (self.q / self.dx) + 1.0

    def solve(self, rho):
        rk = xp.fft.rfft(rho)
        Ek = self.G * rk
        return xp.fft.irfft(Ek, self.Nx), Ek

    def field_at_particles(self, x):
        i, ip, f = self._weights(x)
        rho = self.deposit(i, ip, f)
        E, Ek = self.solve(rho)
        Ep = E[i] * (1.0 - f) + E[ip] * f
        return E, Ek, Ep, rho

    # -- time integration --------------------------------------------------
    def run(self, t_end, modes=(1,), snap_times=(), snap_n=2000, snap_seed=0,
            hist_times=(), hist_bins=(128, 128), hist_vrange=(-6, 6),
            store_spectrum=False, progress=False):
        """Advance to t_end and return a dict of diagnostics.

        Diagnostics are recorded every step at integer times t_n:
        field energy W_E = (1/2) sum E^2 dx, kinetic energy (average of the
        two neighbouring half-step values), momentum, complex Fourier
        amplitudes 2*E_hat[m] of the requested mode numbers m.  Phase-space
        samples (snap_n particles, same particles every time) and 2D
        histograms of f(x, v) are taken at the requested times.
        """
        dt, qm = self.dt, self.qm
        nsteps = int(round(t_end / dt))
        modes = list(modes)
        tt = np.zeros(nsteps + 1)
        WE = np.zeros(nsteps + 1)
        KE = np.zeros(nsteps + 1)
        P = np.zeros(nsteps + 1)
        Em = np.zeros((nsteps + 1, len(modes)), dtype=complex)
        spec = (np.zeros((nsteps + 1, self.Nx // 2 + 1)) if store_spectrum
                else None)
        snap_steps = {int(round(ts / dt)): ts for ts in snap_times}
        hist_steps = {int(round(ts / dt)): ts for ts in hist_times}
        rng = np.random.default_rng(snap_seed)
        idx = np.sort(rng.choice(self.N, size=min(snap_n, self.N),
                                 replace=False))
        idx_x = xp.asarray(idx)
        snaps, hists = [], []

        E, Ek, Ep, _ = self.field_at_particles(self.x)
        vh = self.v - 0.5 * dt * qm * Ep          # v at t = -dt/2
        mfac = 0.5 * self.m
        for n in range(nsteps + 1):
            vnew = vh + dt * qm * Ep              # v at t_n + dt/2
            tt[n] = self.t
            WE[n] = float(0.5 * xp.sum(E * E) * self.dx)
            KE[n] = float(mfac * 0.5 * (xp.sum(vh * vh) + xp.sum(vnew * vnew)))
            P[n] = float(self.m * 0.5 * xp.sum(vh + vnew))
            ek = to_numpy(Ek) / self.Nx
            Em[n] = 2.0 * ek[modes]
            if spec is not None:
                spec[n] = np.abs(2.0 * ek) ** 2
            if n in snap_steps or n in hist_steps:
                vint = 0.5 * (vh + vnew)
                if n in snap_steps:
                    snaps.append((self.t, to_numpy(self.x[idx_x]),
                                  to_numpy(vint[idx_x])))
                if n in hist_steps:
                    H, xe, ve = np.histogram2d(
                        to_numpy(self.x), to_numpy(vint), bins=hist_bins,
                        range=[[0, self.L], list(hist_vrange)])
                    hists.append((self.t, H, xe, ve))
            if n == nsteps:
                self.v = 0.5 * (vh + vnew)
                break
            self.x += dt * vnew
            xp.mod(self.x, self.L, out=self.x)
            vh = vnew
            self.t = (n + 1) * dt
            E, Ek, Ep, _ = self.field_at_particles(self.x)
            if progress and n % 500 == 0:
                print(f"  step {n}/{nsteps}", flush=True)
        out = dict(t=tt, WE=WE, KE=KE, P=P, Ek=Em, modes=np.array(modes),
                   snaps=snaps, hists=hists)
        if spec is not None:
            out["spec"] = spec
        return out


# ---------------------------------------------------------------------------
# Analysis helpers
# ---------------------------------------------------------------------------
def fit_growth(t, amp, lo_factor=50.0, hi_frac=0.05, t_early=5.0,
               lo_sat_frac=0.0):
    """Fit ln|amp| = ln A + gamma t over the clean exponential phase.

    The starting level a0 is the largest amplitude during the first t_early
    time units (seed plus noise plus the stable roots the seed excites).
    Window: from the last upward crossing of lo_factor * a0 to the last
    upward crossing of hi_frac * (first saturation maximum).  With
    lo_factor = 50 the non-growing roots contribute at most about 2 percent
    of the amplitude at the window start and much less after.  For weak
    instabilities whose noise grows during the run, lo_sat_frac > 0 raises
    the lower level to lo_sat_frac * (saturation amplitude).  Returns
    (gamma, (t0, t1), e-folds in the window, slope standard error).
    """
    a = np.abs(amp)
    # first saturation peak (not the global maximum, which can come later
    # in the nonlinear phase): first crossing of 0.3 * max, then follow the
    # rise until the amplitude falls 30 percent below its running maximum
    ic = int(np.argmax(a >= 0.3 * a.max()))
    j, run = ic, a[ic]
    while j + 1 < len(a) and a[j + 1] > 0.7 * run:
        j += 1
        run = max(run, a[j])
    i_sat = ic + int(np.argmax(a[ic:j + 1]))
    a0 = a[t <= t_early].max()
    hi = hi_frac * a[i_sat]
    lo = max(lo_factor * a0, lo_sat_frac * a[i_sat])
    seg = np.arange(0, i_sat + 1)
    below_hi = np.where(a[seg] < hi)[0]
    if len(below_hi) == 0 or lo >= hi:
        return np.nan, (np.nan, np.nan), 0.0, np.nan
    i1 = seg[below_hi[-1]]
    seg2 = np.arange(0, i1 + 1)
    below_lo = np.where(a[seg2] < lo)[0]
    i0 = seg2[below_lo[-1]] + 1 if len(below_lo) else 0
    if i1 - i0 < 5:
        return np.nan, (t[i0], t[i1]), 0.0, np.nan
    tw, yw = t[i0:i1 + 1], np.log(a[i0:i1 + 1])
    p, cov = np.polyfit(tw, yw, 1, cov=True)
    efolds = yw[-1] - yw[0]
    return p[0], (tw[0], tw[-1]), efolds, float(np.sqrt(cov[0, 0]))


def energy_peaks(t, W):
    """Indices of local maxima of W (strict, interior points)."""
    return np.where((W[1:-1] > W[:-2]) & (W[1:-1] >= W[2:]))[0] + 1


def fit_damped_energy(t, W, t0, t1):
    """Fit W(t) = A exp(2 gamma t) cos^2(omega t + phi) on [t0, t1].

    Step 1 (initial guess, no theory input): linear fit of ln W at its local
    maxima gives 2*gamma, and the mean spacing of the maxima gives
    pi/omega.  Step 2: nonlinear least squares with residuals scaled by the
    fitted envelope, so late, small-amplitude cycles count as much as early
    ones.  Returns dict with gamma, omega and both estimates.
    """
    from scipy.optimize import least_squares
    m = (t >= t0) & (t <= t1)
    tw, Ww = t[m], W[m]
    pk = energy_peaks(tw, Ww)
    tp, Wp = tw[pk], Ww[pk]
    # refine each peak with a parabola through its three samples
    tpr = []
    for j in pk:
        y0, y1, y2 = np.log(Ww[j - 1]), np.log(Ww[j]), np.log(Ww[j + 1])
        den = y0 - 2 * y1 + y2
        d = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        tpr.append(tw[j] + d * (tw[1] - tw[0]))
    tpr = np.array(tpr)
    sl = np.polyfit(tpr, np.log(Wp), 1)
    g_peak = 0.5 * sl[0]
    w_peak = np.pi / np.mean(np.diff(tpr))

    def model(p, tt):
        lnA, g, w, ph = p
        return np.exp(lnA + 2 * g * tt) * np.cos(w * tt + ph) ** 2

    def resid(p):
        env = np.exp(p[0] + 2 * p[1] * tw)
        return (model(p, tw) - Ww) / env

    ph0 = -w_peak * tpr[0]
    p0 = [sl[1], g_peak, w_peak, ph0]
    best = None
    for dph in (0.0, 0.3, -0.3):
        r = least_squares(resid, [p0[0], p0[1], p0[2], p0[3] + dph],
                          xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if best is None or r.cost < best.cost:
            best = r
    lnA, g, w, ph = best.x
    # parameter standard errors from the Jacobian
    J = best.jac
    dof = max(1, len(tw) - 4)
    s2 = 2 * best.cost / dof
    try:
        cov = np.linalg.inv(J.T @ J) * s2
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(4, np.nan)
    return dict(gamma=g, omega=abs(w), gamma_err=err[1], omega_err=err[2],
                gamma_peak=g_peak, omega_peak=w_peak, lnA=lnA, phase=ph,
                t0=t0, t1=t1, n_peaks=len(pk), rms_rel_resid=float(
                    np.sqrt(np.mean(best.fun ** 2))))
