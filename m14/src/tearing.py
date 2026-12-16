"""tearing.py : cylindrical (large aspect ratio, zero beta) outer-region tearing solver.

Outer (Newcomb) equation for the perturbed helical flux psi1(r), radius normalized to a:
    psi'' + psi'/r - (m^2/r^2) psi - K(r) psi = 0,
    K(r) = (q/r) J'(r) / (1 - n q/m),
    J(r) = (1/r) d/dr (r^2/q)   (= mu0 R0 j_z / B0, so J(0) = 2/q0).
(Wesson, Tokamaks, ch. 6; Furth, Rutherford and Selberg 1973.)

Delta' r_s = r_s [psi'/psi]_{r_s - eps}^{r_s + eps}, eps -> 0.
Inner side: psi ~ r^m at the axis. Outer side: vacuum for r > 1 with an ideal wall at b
(b = inf: no wall). A jump of J at the plasma edge (J(1-) != 0) is included as a
delta function in J'.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


class Profile:
    """Cylindrical equilibrium defined by callables q(r), J(r), dJ(r) on 0 <= r <= 1."""
    def __init__(self, q, J, dJ, name=""):
        self.q, self.J, self.dJ, self.name = q, J, dJ, name

    def rs(self, m, n):
        qs = m / n
        r = np.linspace(1e-4, 1.0, 4001)
        f = self.q(r) - qs
        idx = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]
        if len(idx) == 0:
            return None
        i = idx[0]
        return brentq(lambda x: self.q(x) - qs, r[i], r[i + 1], xtol=1e-14)


def _rhs(prof, m, n):
    def f(r, y):
        q = prof.q(r)
        K = (q / r) * prof.dJ(r) / (1.0 - n * q / m)
        return [y[1], -y[1] / r + (m * m / (r * r) + K) * y[0]]
    return f


def edge_logderiv(prof, m, n, b):
    """psi'/psi at r = 1- (inside plasma edge) from the vacuum solution and wall at b."""
    if np.isinf(b):
        L = -m                      # psi ~ r^-m
    else:
        # psi = r^m - b^(2m) r^-m  (psi(b) = 0)
        L = m * (1 + b ** (2 * m)) / (1 - b ** (2 * m))
    # J' contains -J(1-) delta(r-1): [psi'] = K-integral -> psi'(1-) = psi'(1+) - jump
    q1 = prof.q(1.0)
    jump = (q1 / 1.0) * (0.0 - prof.J(1.0 - 1e-12)) / (1.0 - n * q1 / m)
    return L - jump


def delta_prime(prof, m, n, b=np.inf, eps=1e-6, rtol=1e-11, atol=1e-14, r0=1e-4,
                return_sol=False, rs=None):
    """Delta' r_s for mode m/n. eps = distance from r_s where log derivatives are taken."""
    if rs is None:
        rs = prof.rs(m, n)
    if rs is None:
        return None
    f = _rhs(prof, m, n)
    # inner
    y0 = [r0 ** m, m * r0 ** (m - 1)]
    si = solve_ivp(f, (r0, rs - eps), y0, method="DOP853", rtol=rtol, atol=atol,
                   dense_output=return_sol)
    Li = si.y[1, -1] / si.y[0, -1]
    # outer
    Le = None if b == 1.0 else edge_logderiv(prof, m, n, b)
    yb = [0.0, 1.0] if b == 1.0 else [1.0, Le]
    so = solve_ivp(f, (1.0 - 1e-7, rs + eps), yb, method="DOP853", rtol=rtol, atol=atol,
                   dense_output=return_sol)
    Lo = so.y[1, -1] / so.y[0, -1]
    D = rs * (Lo - Li)
    if return_sol:
        return D, rs, si, so
    return D


def delta_prime_extrap(prof, m, n, b=np.inf, eps_list=(1e-3, 3e-4, 1e-4, 3e-5, 1e-5)):
    """Fit Delta'(eps) = D0 + c1 eps ln eps + c2 eps and return D0 plus raw values."""
    rs = prof.rs(m, n)
    if rs is None:
        return None, None, None
    e = np.array(eps_list)
    D = np.array([delta_prime(prof, m, n, b, eps=x, rs=rs) for x in e])
    A = np.vstack([np.ones_like(e), e * np.log(e), e]).T
    c = np.linalg.lstsq(A, D, rcond=None)[0]
    return float(c[0]), rs, D


def delta_prime_rk4(prof, m, n, N, b=np.inf, eps=1e-4, r0=1e-4):
    """Fixed-grid RK4 version (N steps per side, grid clustered toward r_s) for
    grid-convergence checks independent of the adaptive integrator."""
    rs = prof.rs(m, n)
    f = _rhs(prof, m, n)

    def march(ra, rb, y):
        # cluster: s uniform in [0,1], r = rb + (ra-rb)*(1-s)^2 ... use tanh-free power map
        s = np.linspace(0, 1, N + 1)
        r = ra + (rb - ra) * (1 - (1 - s) ** 2)
        y = np.array(y, float)
        for k in range(N):
            h = r[k + 1] - r[k]
            x = r[k]
            k1 = np.array(f(x, y)); k2 = np.array(f(x + h / 2, y + h / 2 * k1))
            k3 = np.array(f(x + h / 2, y + h / 2 * k2)); k4 = np.array(f(x + h, y + h * k3))
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        return y
    yi = march(r0, rs - eps, [r0 ** m, m * r0 ** (m - 1)])
    yo = march(1.0, rs + eps, [0.0, 1.0] if b == 1.0 else [1.0, edge_logderiv(prof, m, n, b)])
    return rs * (yo[1] / yo[0] - yi[1] / yi[0])


def delta_prime_w(prof, m, n, w, b=np.inf, rs=None):
    """Crude nonlinear Delta'(w): log-derivative jump evaluated across the island,
    at r_s - w/2 and r_s + w/2 (w normalized to a). Returns Delta'(w) * r_s."""
    return delta_prime(prof, m, n, b, eps=w / 2, rs=rs)


# ---------------------------------------------------------------- profile families
def wesson(nu, qa):
    """j = j0 (1 - r^2)^nu, q0 = qa/(nu+1) (Wesson 1978)."""
    def q(r):
        r = np.asarray(r, float)
        x = r * r
        out = np.where(x < 1e-8, qa / (nu + 1) * (1 + nu * x / 2),
                       qa * x / np.maximum(1 - (1 - x) ** (nu + 1), 1e-300))
        return out
    J0 = 2 * (nu + 1) / qa
    J = lambda r: J0 * np.clip(1 - np.asarray(r) ** 2, 0, None) ** nu
    dJ = lambda r: J0 * nu * np.clip(1 - np.asarray(r) ** 2, 0, None) ** (nu - 1) * (-2 * np.asarray(r))
    return Profile(q, J, dJ, f"Wesson nu={nu:.3g} qa={qa}")


def smoothed_step(qc, r1, width):
    """Uniform current J = 2/qc for r < r1, zero outside, smoothed by tanh of given width."""
    from scipy.interpolate import CubicSpline
    J = lambda r: (1.0 / qc) * (1 - np.tanh((np.asarray(r) - r1) / width))
    dJ = lambda r: -(1.0 / qc) * (1 - np.tanh((np.asarray(r) - r1) / width) ** 2) / width
    rr = np.concatenate([np.linspace(0, 1, 20001)])
    integrand = J(rr) * rr
    cum = np.concatenate([[0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(rr))])
    # r^2/q = cum  -> q = r^2/cum ; near axis q -> 2/J(0)
    qq = np.where(rr > 1e-6, rr ** 2 / np.maximum(cum, 1e-300), 2 / J(0.0))
    qq[0] = 2 / J(0.0)
    cs = CubicSpline(rr, qq)
    return Profile(lambda r: cs(r), J, dJ, f"step qc={qc} r1={r1} w={width}")


def step_analytic(m, n, qc, r1, b=np.inf):
    """Exact Delta' r_s for the sharp step (derived in writeup)."""
    sig = n * qc / m
    rs = r1 * np.sqrt(m / (n * qc))
    A = 1 - 1 / (m * (1 - sig))
    B = r1 ** (2 * m) / (m * (1 - sig))
    Li = m * (A - B * rs ** (-2 * m)) / (A + B * rs ** (-2 * m))
    if np.isinf(b):
        Lo = -m
    else:
        y = (b / rs) ** (2 * m)
        Lo = m * (1 + y) / (1 - y)
    return Lo - Li, rs
