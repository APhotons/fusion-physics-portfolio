"""ia_dispersion.py: kinetic ion-acoustic roots for two Maxwellian species.

Units (same as Module 4): omega_pe = 1, eps0 = 1, electron q/m = -1,
Te = 1 so vte = 1 and lengths are in lambda_De.  Ions: charge +1,
density 1, mass M (= mi/me), temperature Ti = Te / tau with tau = Te/Ti,
so vti = sqrt(Ti / M) and lambda_Di^2 = Ti.

Dispersion relation
    D(omega, k) = 1 + sum_s [1 + zeta_s Z(zeta_s)] / (k lambda_Ds)^2 = 0,
    zeta_s = omega / (sqrt(2) k vts),
with Z(zeta) = i sqrt(pi) wofz(zeta) (already Landau-continued).
"""
from __future__ import annotations

import numpy as np
from dispersion import Z, solve_complex

SQRT2 = np.sqrt(2.0)


def D(omega, k, tau, M):
    """Two-species Maxwellian dielectric function (Te = 1, Ti = 1/tau)."""
    Ti = 1.0 / tau
    vti = np.sqrt(Ti / M)
    ze = omega / (SQRT2 * k * 1.0)
    zi = omega / (SQRT2 * k * vti)
    chi_e = (1.0 + ze * Z(ze)) / k ** 2
    chi_i = (1.0 + zi * Z(zi)) / (k ** 2 * Ti)
    return 1.0 + chi_e + chi_i


def fluid_omega(k, tau, M, gamma_i=3.0):
    """Fluid estimate omega = k cs / sqrt(1 + k^2 lambda_De^2),
    cs = sqrt((Te + gamma_i Ti) / mi), isothermal electrons, adiabatic
    1D ions (gamma_i = 3)."""
    cs = np.sqrt((1.0 + gamma_i / tau) / M)
    return k * cs / np.sqrt(1.0 + k ** 2)


def weak_damping_gamma(k, tau, M):
    """Textbook weak-damping estimate (cold-ion acoustic frequency,
    electron term plus ion term), e.g. Chen eq. 7-133 extended with
    the 1/(1 + k^2) dispersion:
      gamma/omega = -sqrt(pi/8) [ sqrt(1/M)
                    + tau^{3/2} exp(-tau/(2(1+k^2)) - 3/2) ] / (1+k^2)^{3/2}
    Only meant for tau >> 1."""
    w = fluid_omega(k, tau, M)
    q = 1 + k ** 2
    g = -np.sqrt(np.pi / 8) * (np.sqrt(1.0 / M)
                               + tau ** 1.5 * np.exp(-tau / (2 * q) - 1.5)) \
        / q ** 1.5
    return w * g


def ia_root(k, tau, M, tau_start=40.0, nstep=400):
    """Least-damped ion-acoustic root by continuation in tau from
    tau_start (very weakly damped, fluid guess is excellent) down to tau."""
    taus = np.geomspace(tau_start, tau, nstep) if tau < tau_start else [tau]
    t0 = taus[0]
    w = fluid_omega(k, t0, M) * (1 - 0.01j)
    w = solve_complex(lambda om: D(om, k, t0, M), w, tol=1e-10)
    for t in taus[1:]:
        w = solve_complex(lambda om, t=t: D(om, k, t, M), w, tol=1e-10)
    return w


def scan_roots(k, tau, M, guesses):
    """Find several roots from a list of guesses (to check which is least
    damped).  Returns unique roots sorted by damping."""
    out = []
    for g in guesses:
        try:
            w = solve_complex(lambda om: D(om, k, tau, M), g, tol=1e-10)
        except Exception:
            continue
        if w.real > 1e-6 and not any(abs(w - o) < 1e-7 for o in out):
            out.append(w)
    return sorted(out, key=lambda w: -w.imag)


if __name__ == "__main__":
    k = 0.3
    for M in (100, 25):
        for tau in (1, 3, 10, 20):
            w = ia_root(k, tau, M)
            wf = fluid_omega(k, tau, M)
            grid = [a + 1j * b for a in np.linspace(0.2, 3, 12) * wf
                    for b in np.linspace(-1.5, -0.01, 10) * wf]
            r = scan_roots(k, tau, M, grid)
            print(f"M={M} tau={tau}: root {w.real:.6f}{w.imag:+.6f}j "
                  f"g/w={w.imag/w.real:+.4f} fluid {wf:.6f} "
                  f"({100*(wf/w.real-1):+.2f}%) weak-g "
                  f"{weak_damping_gamma(k,tau,M):+.6f}  |D|="
                  f"{abs(D(w,k,tau,M)):.1e}")
            print("    other roots:", ", ".join(f"{x:.5f}" for x in r[:4]))
