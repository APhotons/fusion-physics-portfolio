"""sawlib.py : 1D cylindrical sawtooth model (Module 16).

Geometry: periodic cylinder, minor radius a (area-equivalent radius of the Module 2
boundary), length 2 pi R0, uniform axial field B0. Poloidal flux per unit length psi(r)
with B_theta = dpsi/dr, safety factor q = r B0 / (R0 B_theta).

Pieces
  * kadomtsev(): full reconnection (Kadomtsev 1975). Helical flux for the m = n = 1 mode,
        psi*(r) = psi(r) - psi(0) - B0 r^2 / (2 R0),   dpsi*/dr = B_theta (1 - q),
    rises from 0 to a maximum at r1 (q = 1) and returns to 0 at the mixing radius r_mix.
    Surfaces of equal psi* inside (r_in < r1) and outside (r1 < r_out < r_mix) merge into one
    surface whose enclosed area is the difference: r_new^2 = r_out^2 - r_in^2.
    Temperature on the merged surface is the area-weighted mix of the two shells
    (uniform density, so thermal energy is conserved).
  * Diffusion(): resistive current diffusion d psi/dt = (eta/mu0) (1/r) d/dr (r dpsi/dr)
    (i.e. d psi/dt = E_z up to a gauge constant), Crank-Nicolson in time, 2nd-order finite
    differences on nodes r_i = i dr, fixed total current B_theta(a) = const (Neumann BC).
  * Heat(): dT/dt = chi (1/r) d/dr (r dT/dr) + S(r), S chosen so the assumed Te profile is the
    steady state; backward Euler (stiff), Dirichlet T(a).
  * spitzer_eta(): parallel Spitzer resistivity, Z = 1 (Spitzer and Harm 1953; numerical
    form from the NRL Plasma Formulary, Huba 2019): eta = 5.2e-5 lnL / Te[eV]^1.5 Ohm m.
"""
import numpy as np
from scipy.linalg import solve_banded
from scipy.interpolate import CubicSpline

MU0 = 4e-7 * np.pi


def spitzer_eta(Te_keV, lnL=17.0):
    return 5.2e-5 * lnL / (np.asarray(Te_keV) * 1e3) ** 1.5


class Grid:
    def __init__(self, a, N):
        self.a, self.N = a, N
        self.r = np.linspace(0.0, a, N + 1)
        self.dr = a / N


def radial_laplacian_bands(g):
    """Return (lower, diag, upper) of L f = (1/r) d/dr(r df/dr) on nodes 0..N, with the axis
    row using L f_0 = 4 (f_1 - f_0)/dr^2 and the edge row left for the caller (ghost node)."""
    r, dr, N = g.r, g.dr, g.N
    lo = np.zeros(N + 1); di = np.zeros(N + 1); up = np.zeros(N + 1)
    i = np.arange(1, N)
    rp, rm = r[i] + dr / 2, r[i] - dr / 2
    lo[i] = rm / (r[i] * dr**2); up[i] = rp / (r[i] * dr**2); di[i] = -(rp + rm) / (r[i] * dr**2)
    di[0] = -4 / dr**2; up[0] = 4 / dr**2
    # edge: ghost f_{N+1} = f_{N-1} + 2 dr g'  ->  coefficients (handled by caller's rhs)
    rp, rm = r[N] + dr / 2, r[N] - dr / 2
    lo[N] = (rm + rp) / (r[N] * dr**2); di[N] = -(rp + rm) / (r[N] * dr**2)
    ghost_coef = rp / (r[N] * dr**2) * 2 * dr      # multiplies the edge derivative
    return lo, di, up, ghost_coef


def apply_L(lo, di, up, f):
    out = di * f
    out[1:] += lo[1:] * f[:-1]
    out[:-1] += up[:-1] * f[1:]
    return out


class Diffusion:
    """Crank-Nicolson resistive diffusion of psi with fixed edge B_theta (total current)."""

    def __init__(self, g, Btheta_a):
        self.g = g
        self.lo, self.di, self.up, self.gc = radial_laplacian_bands(g)
        self.Ba = Btheta_a

    def step(self, psi, D, dt):
        """D = eta/mu0 on nodes (held over the step)."""
        lo, di, up = self.lo * D, self.di * D, self.up * D
        src = np.zeros_like(psi); src[-1] = D[-1] * self.gc * self.Ba
        rhs = psi + 0.5 * dt * apply_L(lo, di, up, psi) + dt * src
        ab = np.zeros((3, psi.size))
        ab[0, 1:] = -0.5 * dt * up[:-1]
        ab[1] = 1 - 0.5 * dt * di
        ab[2, :-1] = -0.5 * dt * lo[1:]
        return solve_banded((1, 1), ab, rhs)


class Heat:
    """Backward-Euler heat diffusion with a source that holds T_ss as the steady state."""

    def __init__(self, g, chi, T_ss):
        self.g, self.chi, self.T_ss = g, chi, T_ss.copy()
        lo, di, up, _ = radial_laplacian_bands(g)
        self.lo, self.di, self.up = chi * lo, chi * di, chi * up
        self.S = -apply_L(self.lo, self.di, self.up, T_ss)
        self.S[-1] = 0.0

    def step(self, T, dt):
        rhs = T + dt * self.S
        ab = np.zeros((3, T.size))
        ab[0, 1:] = -dt * self.up[:-1]
        ab[1] = 1 - dt * self.di
        ab[2, :-1] = -dt * self.lo[1:]
        # Dirichlet edge
        ab[1, -1] = 1.0; ab[2, -2] = 0.0; rhs[-1] = self.T_ss[-1]
        return solve_banded((1, 1), ab, rhs)


# ---------------------------------------------------------------------------
def q_of_psi(g, psi, B0, R0):
    """q on nodes. Axis from the local curvature: B_theta ~ (psi'') r with psi'' from a
    least-squares fit psi = c0 + c2 r^2 + c4 r^4 over the first 6 nodes."""
    r = g.r
    Bt = np.gradient(psi, r, edge_order=2)
    q = np.empty_like(psi)
    q[1:] = r[1:] * B0 / (R0 * Bt[1:])
    k = 6
    A = np.vstack([np.ones(k), r[:k]**2, r[:k]**4]).T
    c = np.linalg.lstsq(A, psi[:k], rcond=None)[0]
    q[0] = B0 / (R0 * 2 * c[1])
    return q


def psi_from_q(r, q, B0, R0):
    Bt = r * B0 / (R0 * q)
    # cumulative trapezoid on a fine grid is accurate enough because Bt is smooth
    psi = np.concatenate([[0.0], np.cumsum(0.5 * (Bt[1:] + Bt[:-1]) * np.diff(r))])
    return psi


def _bisect(f, lo, hi, n=60):
    flo = f(lo)
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        same = np.sign(fm) == np.sign(flo)
        lo = np.where(same, mid, lo); flo = np.where(same, fm, flo)
        hi = np.where(same, hi, mid)
    return 0.5 * (lo + hi)


def kadomtsev(g, psi, T, B0, R0, nlev=6001, check=True):
    """Full Kadomtsev reconnection. Returns (psi_new, T_new, info) or (psi, T, None) if q0 >= 1."""
    r = g.r
    hs = psi - psi[0] - B0 * r**2 / (2 * R0)
    sp = CubicSpline(r, hs)
    i_max = int(np.argmax(hs))
    if hs[i_max] <= 0 or i_max == 0:
        return psi, T, None
    # r1: root of dpsi*/dr near the max node
    d1 = sp.derivative()
    lo_b, hi_b = r[max(i_max - 1, 0)], r[min(i_max + 1, g.N)]
    r1 = float(_bisect(lambda x: d1(x), np.array(lo_b), np.array(hi_b)))
    hmax = float(sp(r1))
    # r_mix: first zero of psi* beyond r1
    idx = np.where((hs[:-1] > 0) & (hs[1:] <= 0) & (r[:-1] >= r1 - g.dr))[0]
    if len(idx) == 0:
        raise RuntimeError("psi* does not return to zero inside the plasma")
    j = idx[0]
    rmix = float(_bisect(lambda x: sp(x), np.array(r[j]), np.array(r[j + 1])))
    # parameterize levels by the inner radius: r_in = r1 (1 - s^2)
    s = np.linspace(0.0, 1.0, nlev)
    r_in = r1 * (1 - s**2)
    L = sp(r_in); L[0] = hmax; L[-1] = 0.0
    r_out = _bisect(lambda x: sp(x) - L, np.full(nlev, r1), np.full(nlev, rmix))
    r_out[0] = r1; r_out[-1] = rmix
    r_new2 = r_out**2 - r_in**2
    r_new = np.sqrt(np.maximum(r_new2, 0.0))
    if np.any(np.diff(r_new) <= 0):
        raise RuntimeError("non-monotonic reconnection map")
    # temperature mixing (area weights)
    Tsp = CubicSpline(r, T)
    dA_in = -np.gradient(r_in**2, s)
    dA_out = np.gradient(r_out**2, s)
    w = dA_in + dA_out
    T_mix = (Tsp(r_in) * dA_in + Tsp(r_out) * dA_out) / np.where(w > 0, w, 1)
    T_mix[0] = 0.5 * (Tsp(r1) + Tsp(r1))       # merged axis surface = the q = 1 shell
    inside = r < rmix
    hs_new = hs.copy(); T_new = T.copy()
    hs_new[inside] = np.interp(r[inside], r_new, L)
    T_new[inside] = np.interp(r[inside], r_new, T_mix)
    psi_new = hs_new + psi[0] + B0 * r**2 / (2 * R0)
    info = dict(r1=r1, r_mix=rmix, psi_star_max=hmax)
    if check:
        info.update(conservation_checks(g, hs, hs_new, T, T_new, rmix, sp, r_new, L))
        # map-level energy: (1/2) int T_mix dA_new over the level parameter vs the
        # direct integral int_0^rmix T r dr (tests that the two shells tile [0, rmix])
        rf = np.linspace(0, rmix, 200001)
        E_direct = np.trapezoid(Tsp(rf) * rf, rf)
        E_map = 0.5 * np.trapezoid(T_mix * w, s)
        info["energy_rel_err_map"] = float((E_map - E_direct) / E_direct)
        info["T_jump_at_rmix_keV"] = float(T_mix[-1] - Tsp(rmix))
    return psi_new, T_new, info


def conservation_checks(g, hs, hs_new, T, T_new, rmix, sp, r_new, L):
    r = g.r
    # helical flux: area with psi* > level, before (exact spline) vs after (grid profile)
    rf = np.linspace(0, rmix, 200001)
    before = sp(rf)
    after = np.interp(rf, r, hs_new)
    levels = np.linspace(0.02, 0.98, 49) * hs.max()
    dA = []
    for lv in levels:
        Ab = np.trapezoid((before > lv) * 2 * rf, rf)
        Aa = np.trapezoid((after > lv) * 2 * rf, rf)
        dA.append(abs(Aa - Ab) / rmix**2)
    # continuous map check (independent of grid): area under each level from the map itself
    # equals r_out^2 - r_in^2 by construction; report the grid-sampled error above.
    # energy within r_mix (uniform density): integral of T r dr
    Tsp_b, Tsp_a = CubicSpline(r, T), None
    Eb = np.trapezoid(Tsp_b(rf) * rf, rf)
    Ea = np.trapezoid(np.interp(rf, r, T_new) * rf, rf)
    # total thermal energy over the whole cylinder on the grid
    Eb_tot = np.trapezoid(T * r, r); Ea_tot = np.trapezoid(T_new * r, r)
    return dict(helical_flux_area_maxrelerr=float(max(dA)),
                energy_rel_err_inside_rmix=float((Ea - Eb) / Eb),
                energy_rel_err_total_grid=float((Ea_tot - Eb_tot) / Eb_tot),
                T_flat_equivalent_keV=float(2 * Eb / rmix**2))
