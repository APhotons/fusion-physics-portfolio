"""dispersion.py: kinetic (Vlasov) dispersion relations and their roots.

Conventions (same normalized units as pic1d.py)
-----------------------------------------------
* omega_p = 1 is the TOTAL electron plasma frequency.
* A Maxwellian component s with density fraction n_s/n0, drift u_s and
  thermal speed vt_s (standard deviation of the 1D Maxwellian) has
  susceptibility

      chi_s(omega, k) = (n_s/n0) / (k vt_s)^2 * [1 + zeta_s Z(zeta_s)],
      zeta_s = (omega - k u_s) / (sqrt(2) k vt_s),

  with Z the plasma dispersion function, Z(zeta) = i sqrt(pi) w(zeta) and
  w = scipy.special.wofz (the Faddeeva function).  Because w is entire,
  this Z is already the analytic (Landau) continuation into Im(zeta) < 0,
  which is what damped roots need.
* Landau damping (one Maxwellian, vth = 1, lengths in lambda_D):
      1 + (1/(k lambda_D)^2) [1 + zeta Z(zeta)] = 0.
* Symmetric two-stream: two beams with n_s/n0 = 1/2 at u = +v0 and -v0,
  thermal spread vt each.  Cold limit:
      1 = (1/2)/(omega - k v0)^2 + (1/2)/(omega + k v0)^2,
  whose maximum growth rate is gamma_max = omega_p/(2 sqrt 2) = 0.35355 at
  k v0 = sqrt(3/8) omega_p = 0.61237 omega_p.
"""
from __future__ import annotations

import numpy as np
from scipy.special import wofz, dawsn
from scipy.optimize import root, brentq

SQRT2 = np.sqrt(2.0)


def Z(zeta):
    """Plasma dispersion function (Fried and Conte), analytic everywhere."""
    return 1j * np.sqrt(np.pi) * wofz(zeta)


def chi_maxwellian(omega, k, vt, frac=1.0, drift=0.0):
    zeta = (omega - k * drift) / (SQRT2 * k * vt)
    return frac / (k * vt) ** 2 * (1.0 + zeta * Z(zeta))


# ---------------------------------------------------------------------------
# Landau damping
# ---------------------------------------------------------------------------
def eps_landau(omega, k):
    """Dielectric function of a single Maxwellian (vth = 1, lambda_D = 1)."""
    return 1.0 + chi_maxwellian(omega, k, 1.0)


def solve_complex(fun, guess, tol=1e-12):
    """Find a complex root of fun near guess with a 2D real root finder."""
    def f2(p):
        val = fun(p[0] + 1j * p[1])
        return [val.real, val.imag]
    sol = root(f2, [guess.real, guess.imag], method="hybr",
               options={"xtol": 1e-14})
    w = sol.x[0] + 1j * sol.x[1]
    res = abs(fun(w))
    if res > tol:  # hybr may flag "no progress" when already converged
        raise RuntimeError(f"root not converged near {guess}: |D|={res:.2e}")
    return w


def landau_root(k):
    """Least-damped Langmuir root omega = omega_r + i gamma for given k lambda_D.

    Uses continuation in k from k = 0.15, where the weak-damping formula
    (Bohm-Gross frequency, Landau rate) is an excellent starting guess.
    """
    k0 = 0.15
    wr = np.sqrt(1 + 3 * k0 ** 2)
    g = -np.sqrt(np.pi / 8) / k0 ** 3 * np.exp(-1 / (2 * k0 ** 2) - 1.5)
    w = solve_complex(lambda om: eps_landau(om, k0), wr + 1j * g)
    for kk in np.linspace(k0, k, int(np.ceil((k - k0) / 0.005)) + 1)[1:]:
        w = solve_complex(lambda om, kk=kk: eps_landau(om, kk), w)
    return w


# ---------------------------------------------------------------------------
# Two-stream (cold and warm)
# ---------------------------------------------------------------------------
def cold_two_stream_gamma(k, v0=1.0):
    """Growth rate of the cold symmetric two-stream mode (0 if stable)."""
    a2 = (k * v0) ** 2
    b = 0.5
    g2 = np.sqrt(b * b + 4 * a2 * b) - a2 - b
    return np.sqrt(np.maximum(g2, 0.0))


GAMMA_MAX_COLD = 1.0 / (2.0 * SQRT2)
K_MAX_COLD = np.sqrt(3.0 / 8.0)  # in units of omega_p / v0


def eps_two_stream(omega, k, v0=1.0, vt=0.0):
    if vt == 0:
        return 1 - 0.5 / (omega - k * v0) ** 2 - 0.5 / (omega + k * v0) ** 2
    return (1.0 + chi_maxwellian(omega, k, vt, 0.5, +v0)
            + chi_maxwellian(omega, k, vt, 0.5, -v0))


def warm_two_stream_gamma(k, v0=1.0, vt=0.0):
    """Growth rate of the purely growing (omega_r = 0) symmetric two-stream root.

    For symmetric beams eps(i gamma) is real, so the root is bracketed on the
    imaginary axis and found with brentq.  Returns 0.0 when no growing root
    exists (eps(0+) > 0).
    """
    if vt == 0:
        return float(cold_two_stream_gamma(k, v0))
    f = lambda g: eps_two_stream(1j * g, k, v0, vt).real
    glo = 1e-9
    if f(glo) > 0:
        return 0.0
    ghi = 1.0
    while f(ghi) < 0:
        ghi *= 2
    return brentq(f, glo, ghi, xtol=1e-14, rtol=1e-13)


def warm_two_stream_complex_root(k, v0, vt, guess):
    """General complex root (used to confirm that omega_r = 0)."""
    return solve_complex(lambda om: eps_two_stream(om, k, v0, vt), guess,
                         tol=1e-10)


def penrose_threshold():
    """Critical v0/vt for two equal Maxwellian beams (long-wavelength limit).

    Instability needs Re[1 + u Z(u)] = 1 - 2 u D(u) < 0 at u = v0/(sqrt2 vt),
    with D the Dawson function.  Returns v0/vt at marginal stability.
    """
    u = brentq(lambda u: 1 - 2 * u * dawsn(u), 0.5, 2.0, xtol=1e-14)
    return SQRT2 * u


def threshold_vt_at_k(k, v0=1.0):
    """vt/v0 above which the mode k is stable: eps(omega = 0+) = 0."""
    f = lambda vt: eps_two_stream(1e-12j, k, v0, vt).real
    return brentq(f, 1e-3, 2.0, xtol=1e-12)


if __name__ == "__main__":
    for k in (0.3, 0.4, 0.5, 0.6):
        w = landau_root(k)
        print(f"Landau k={k}: omega_r={w.real:.6f} gamma={w.imag:.6f}")
    print("cold gamma_max", GAMMA_MAX_COLD, "at k v0 =", K_MAX_COLD,
          "check", cold_two_stream_gamma(K_MAX_COLD))
    print("Penrose v0/vt =", penrose_threshold())
    print("threshold vt/v0 at k=K_MAX_COLD:", threshold_vt_at_k(K_MAX_COLD))
    for vt in (0.01, 0.1, 0.2, 0.3):
        g = warm_two_stream_gamma(K_MAX_COLD, 1.0, vt)
        r = warm_two_stream_complex_root(K_MAX_COLD, 1.0, vt, 0.05 + 1j * g)
        print(f"vt={vt}: gamma={g:.6f} complex root={r:.6f}")
