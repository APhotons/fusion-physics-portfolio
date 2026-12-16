"""ia_linvlasov.py: linearized Vlasov-Poisson initial-value solver for one
Fourier mode with kinetic electrons and kinetic ions.

This is an independent check on the PIC: it solves the same initial-value
problem (both species start with density 1 + alpha cos(kx), Maxwellian in
velocity, E = 0) exactly in the linear limit, with no particles, no grid in
x and no noise.  The answer is the sum of ALL kinetic roots weighted by how
strongly this initial condition excites them, so fitting it over the same
window as the PIC tells us what the PIC should measure with that window.

Equations (units of ia_pic2species.py):
  d f_s/dt = -i k v f_s - (q_s/m_s) E F_s'(v),   E = -(i/k) sum_s q_s n_s,
  n_s = int f_s dv,  F_s = Maxwellian (unit density, thermal speed v_s).
Streaming is removed exactly with g_s = f_s exp(i k v t); RK4 for the rest.
"""
import numpy as np


def run_linear(k, tau, M, T, dt=0.05, nve=1601, nvi=801, every=20):
    vte, vti = 1.0, np.sqrt(1.0 / tau / M)
    sp = []
    for q, m, vt, nv in ((-1.0, 1.0, vte, nve), (1.0, M, vti, nvi)):
        v = np.linspace(-7 * vt, 7 * vt, nv)
        dv = v[1] - v[0]
        F = np.exp(-v ** 2 / (2 * vt ** 2)) / np.sqrt(2 * np.pi * vt ** 2)
        dF = -v / vt ** 2 * F
        sp.append(dict(q=q, qm=q / m, v=v, dv=dv, F=F, dF=dF))
    g = [s["F"].astype(complex) for s in sp]   # unit density perturbation

    def field(gs, t):
        rho = 0.0
        for s, gg in zip(sp, gs):
            rho = rho + s["q"] * np.sum(gg * np.exp(-1j * k * s["v"] * t)) * s["dv"]
        return -1j / k * rho

    def rhs(gs, t):
        E = field(gs, t)
        return [-s["qm"] * E * s["dF"] * np.exp(1j * k * s["v"] * t)
                for s in sp]

    nsteps = int(round(T / dt))
    ts, ni, ne, Es = [], [], [], []
    for n in range(nsteps + 1):
        t = n * dt
        if n % every == 0:
            dens = [np.sum(gg * np.exp(-1j * k * s["v"] * t)) * s["dv"]
                    for s, gg in zip(sp, g)]
            ts.append(t)
            ne.append(dens[0])
            ni.append(dens[1])
            Es.append(field(g, t))
        if n == nsteps:
            break
        k1 = rhs(g, t)
        k2 = rhs([a + 0.5 * dt * b for a, b in zip(g, k1)], t + 0.5 * dt)
        k3 = rhs([a + 0.5 * dt * b for a, b in zip(g, k2)], t + 0.5 * dt)
        k4 = rhs([a + dt * b for a, b in zip(g, k3)], t + dt)
        g = [a + dt / 6 * (b + 2 * c + 2 * d + e)
             for a, b, c, d, e in zip(g, k1, k2, k3, k4)]
    return dict(t=np.array(ts), n_i=np.array(ni), n_e=np.array(ne),
                E=np.array(Es))


if __name__ == "__main__":
    import sys
    import time
    import warnings
    warnings.filterwarnings("ignore")
    from ia_pic2species import fit_damped_cos
    from ia_dispersion import ia_root
    tic = time.time()
    tau, M, T, t0, t1 = map(float, sys.argv[1:6])
    d = run_linear(0.3, tau, M, T)
    f = fit_damped_cos(d["t"], d["n_i"].real, t0, t1)
    w = ia_root(0.3, tau, M)
    print(f"tau={tau} M={M}: linear-Vlasov fit omega={f['omega']:.5f} "
          f"gamma={f['gamma']:.5f}; root {w.real:.5f} {w.imag:.5f} "
          f"({time.time()-tic:.0f} s)")
