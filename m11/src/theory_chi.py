"""Ion heat diffusivity formulas for Module 11b. All chi in units of
U = q^2 rho_T^2 nu_hat / eps^1.5, rho_T = v_T / Omega0, v_T = sqrt(2T/m),
Omega0 = e B0 / m, and nu_ii = 1/tau_i (Braginskii) = 0.532 nu_hat.

Hinton-Hazeltine (1976) banana limit, lowest order in eps:
    chi_HH = 0.66 eps^(1/2) rho_theta^2 nu_ii,  rho_theta = q rho_T / eps
           = 0.66 q^2 rho_T^2 nu_ii / eps^1.5
Chang-Hinton (1982), pure plasma (alpha = 0), no Shafranov-shift factor
(concentric circular surfaces), as commonly quoted:
    chi_CH = eps^(1/2) rho_theta^2 nu_ii K2
    K2 = (0.66 + 1.88 sqrt(eps) - 1.54 eps) / (1 + 1.03 sqrt(nu*) + 0.31 nu*)
         + 0.58 nu* eps / (1 + 0.74 nu* eps^1.5)
Test-particle banana prediction (no momentum conservation), from the Module 11a
monoenergetic banana coefficient D_b(v) = f_t nu_D(v) q^2 rho(v)^2 / (3 eps^2)
convolved over a Maxwellian with frozen energies:
    D_tp   = < D_b(x) >
    chi_tp = < D_b(x) (x^2 - 3/2)(x^2 - 5/2) >
"""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import erf

import fullop as fo
import theory as th11

SQPI = math.sqrt(math.pi)


def G(x):
    return (erf(x) - 2 * x * np.exp(-x * x) / SQPI) / (2 * x * x)


def maxw(x):
    return 4 / SQPI * x * x * np.exp(-x * x)


def tp_coeffs(eps, ft):
    pre = ft / (3 * math.sqrt(eps))
    f = lambda x: (erf(x) - G(x)) / x
    D = quad(lambda x: maxw(x) * f(x), 1e-8, 12)[0]
    C = quad(lambda x: maxw(x) * f(x) * (x * x - 1.5) * (x * x - 2.5), 1e-8, 12)[0]
    Gt = quad(lambda x: maxw(x) * f(x) * (x * x - 1.5), 1e-8, 12)[0]
    return pre * D, pre * C, pre * Gt


def chi_HH(nustar=None):
    return 0.66 * fo.BRAG_OVER_NUHAT


def K2_CH(eps, nustar):
    return ((0.66 + 1.88 * math.sqrt(eps) - 1.54 * eps) / (1 + 1.03 * math.sqrt(nustar) + 0.31 * nustar)
            + 0.58 * nustar * eps / (1 + 0.74 * nustar * eps ** 1.5))


def chi_CH(eps, nustar):
    return K2_CH(eps, nustar) * fo.BRAG_OVER_NUHAT


def HH_K2_interp(nustar):
    """HH banana-plateau interpolation with the same denominator (no eps corrections)."""
    return 0.66 / (1 + 1.03 * math.sqrt(nustar) + 0.31 * nustar)


if __name__ == "__main__":
    tok = fo.TOK; r0 = 0.25; eps = r0 / tok.R0
    ft = th11.trapped_fraction(tok, r0)
    print("f_t", ft, "tp D, chi, Gamma_T:", tp_coeffs(eps, ft))
    for ns in (0.03, 0.1, 0.3):
        print(ns, "HH", chi_HH(), "CH", chi_CH(eps, ns), "K2", K2_CH(eps, ns))
