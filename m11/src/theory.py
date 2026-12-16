"""Monoenergetic Lorentz-operator neoclassical asymptotes, large aspect ratio.
rho = v / Omega0 (full speed, B0), A = q v / (eps Omega0) = q rho / eps.
  banana:  D_b  = (nu / 3) f_t A^2 = f_t nu q^2 rho^2 / (3 eps^2)  (~0.49 nu q^2 rho^2 / eps^1.5)
  plateau: D_p  = pi q v rho^2 / (16 R0)
  PS:      D_PS = (2/3) nu q^2 rho^2
Derivations: banana from the variational (entropy) form with the passing-particle
function chosen to annihilate the bounce-averaged Lorentz operator; plateau from
the resonant (lambda = 0) response to v_r = (v rho / 2R) sin(theta); PS from the
P0/P1 Legendre moments of the drift-kinetic equation.
"""
import numpy as np
from scipy.integrate import quad


def trapped_fraction(tok, r):
    th = np.linspace(0, 2 * np.pi, 2001)[:-1]
    B = tok.Bmag(tok.R0 + r * np.cos(th), r * np.sin(th))
    h = B / B.max()
    h2 = (h ** 2).mean()
    I = quad(lambda l: l / np.sqrt(np.maximum(1 - l * h, 0)).mean(), 0, 1, limit=200)[0]
    return 1 - 0.75 * h2 * I


def asymptotes(tok, r, v, Omega0):
    eps = r / tok.R0; q = float(tok.q_of_r(r)); rho = v / Omega0
    ft = trapped_fraction(tok, r)
    Dp = np.pi * q * v * rho ** 2 / (16 * tok.R0)
    nu_of = lambda ns: ns * eps ** 1.5 * v / (q * tok.R0)
    Db = lambda ns: ft * nu_of(ns) * q ** 2 * rho ** 2 / (3 * eps ** 2)
    Dps = lambda ns: 2.0 / 3.0 * nu_of(ns) * q ** 2 * rho ** 2
    # crossings (nu*) where asymptotes meet the plateau
    x_bp = Dp / Db(1.0)
    x_pps = Dp / Dps(1.0)
    return dict(eps=eps, q=q, rho=rho, f_t=ft, ft_approx=1.46 * np.sqrt(eps), Dp=Dp,
                Db_coef_over_nuq2rho2_eps15=ft / (3 * np.sqrt(eps)),
                nustar_banana_plateau=x_bp, nustar_plateau_PS=x_pps,
                eps_m15=eps ** -1.5), Db, Dps
