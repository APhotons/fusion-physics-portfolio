"""ballooning.py : s-alpha ideal ballooning equation (Connor, Hastie and Taylor 1978, PRL 40, 396, eq. 10)

    d/dth [ (1 + (s th - a sin th)^2) dF/dth ] + a [cos th + sin th (s th - a sin th)] F = 0

Marginal stability (omega^2 = 0). We shoot the even solution F(0) = 1, F'(0) = 0 outward.
By Sturm comparison (Newcomb-type argument), the equilibrium is unstable if this marginal
solution crosses zero anywhere on 0 < th < infinity. Large-th asymptotics: F -> c0 + c1/th,
so c0 = F + th F' at the end of the integration is the limiting value; c0 < 0 means a zero
crossing beyond the integration window, which we also count as unstable.
"""
import numpy as np
from scipy.integrate import solve_ivp


def rhs(th, y, s, a):
    F, G = y                    # G = (1 + P^2) F'
    P = s * th - a * np.sin(th)
    Q = a * (np.cos(th) + np.sin(th) * P)
    return [G / (1.0 + P * P), -Q * F]


def unstable(s, a, thmax=40 * np.pi, rtol=1e-9, atol=1e-12):
    """True if the marginal even solution has a zero crossing (unstable)."""
    ev = lambda th, y, s, a: y[0]
    ev.terminal = True
    ev.direction = -1
    sol = solve_ivp(rhs, (0, thmax), [1.0, 0.0], args=(s, a), method="DOP853",
                    rtol=rtol, atol=atol, events=ev, max_step=0.25)
    if sol.t_events[0].size > 0:
        return True
    F, G = sol.y[:, -1]
    th = sol.t[-1]
    P = s * th - a * np.sin(th)
    c0 = F + th * G / (1 + P * P)
    return c0 < 0


def alpha_crit(s, amax=3.0, thmax=40 * np.pi, tol=1e-4, da=0.02):
    """Smallest alpha > 0 at which the s-alpha equation is unstable (first-stability boundary).
    Coarse scan in steps of da, then bisection. Returns nan if stable up to amax."""
    a_prev = 0.0
    a = da
    while a <= amax + 1e-12:
        if unstable(s, a, thmax):
            lo, hi = a_prev, a
            while hi - lo > tol:
                mid = 0.5 * (lo + hi)
                if unstable(s, mid, thmax):
                    hi = mid
                else:
                    lo = mid
            return 0.5 * (lo + hi)
        a_prev = a
        a += da
    return np.nan


def alpha_second(s, a1, amax=4.0, thmax=40 * np.pi, tol=1e-3, da=0.05):
    """Upper (second-stability) boundary: smallest alpha > a1 at which it becomes stable again."""
    a_prev = a1
    a = a1 + da
    while a <= amax + 1e-12:
        if not unstable(s, a, thmax):
            lo, hi = a_prev, a
            while hi - lo > tol:
                mid = 0.5 * (lo + hi)
                if not unstable(s, mid, thmax):
                    hi = mid
                else:
                    lo = mid
            return 0.5 * (lo + hi)
        a_prev = a
        a += da
    return np.nan
