"""validate.py : Module 16 validation.
(a) Kadomtsev reconnection on the Module 2 profile: helical-flux area, energy, current.
(b) Parabolic current j = j0 (1 - r^2/a^2): analytic r1 = a sqrt(2(1-q0)), r_mix = sqrt(2) r1,
    and analytic post-crash q_new(r) = 1 / (1 - r^2 / (8 a^2 q0)) inside r_mix.
(c) Resistive diffusion: uniform eta, zero edge-current perturbation (dpsi/dr(a) = 0);
    the mode J0(j11 r/a), j11 = 3.8317 (first zero of J1), decays at rate (eta/mu0) (j11/a)^2.
"""
import os, sys, json
import numpy as np
from scipy.special import j0, jn_zeros
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from sawlib import *

OUT = os.path.join(HERE, "..", "out")
res = {}

# ---------------- (b) parabolic current ----------------
a, B0, R0 = 2.0, 5.3, 6.2
rows = []
for N in (200, 400, 800):
    for q0 in (0.8, 0.9, 0.95):
        g = Grid(a, N); r = g.r
        q = q0 / (1 - r**2 / (2 * a**2))
        # exact psi: B_theta = r B0/(R0 q) = (B0/(R0 q0)) (r - r^3/(2a^2))
        psi = (B0 / (R0 * q0)) * (r**2 / 2 - r**4 / (8 * a**2))
        T = 10 * (1 - (r / a)**2) + 0.5
        psi_n, T_n, info = kadomtsev(g, psi, T, B0, R0)
        r1_an = a * np.sqrt(2 * (1 - q0)); rmix_an = np.sqrt(2) * r1_an
        qn = q_of_psi(g, psi_n, B0, R0)
        ins = (r > 0) & (r < 0.97 * rmix_an)
        q_an = 1 / (1 - r[ins]**2 / (8 * a**2 * q0))
        rows.append(dict(N=N, q0=q0, r1_num=info["r1"], r1_analytic=r1_an,
                         rmix_num=info["r_mix"], rmix_analytic=rmix_an,
                         rmix_over_r1=info["r_mix"] / info["r1"],
                         rmix_rel_err=abs(info["r_mix"] - rmix_an) / rmix_an,
                         q_post_max_rel_err=float(np.max(np.abs(qn[ins] - q_an) / q_an)),
                         q0_post=float(qn[0]),
                         helical_flux_area_maxrelerr=info["helical_flux_area_maxrelerr"],
                         energy_rel_err=info["energy_rel_err_inside_rmix"]))
        print(rows[-1], flush=True)
res["b_parabolic"] = rows

# ---------------- (c) Bessel-mode decay ----------------
rows = []
j11 = jn_zeros(1, 1)[0]
eta = 1e-7; D = eta / MU0
for N in (100, 200, 400):
    g = Grid(a, N); r = g.r
    k = j11 / a; rate_an = D * k**2
    psi = j0(k * r)
    dif = Diffusion(g, 0.0)
    tau = 1 / rate_an; nst = 2000; dt = 2 * tau / nst
    Dv = np.full(N + 1, D)
    ts, amps = [], []
    w = j0(k * r) * r
    norm = np.trapezoid(j0(k * r) * w, r)
    for n in range(nst + 1):
        if n % 50 == 0:
            ts.append(n * dt); amps.append(np.trapezoid(psi * w, r) / norm)
        psi = dif.step(psi, Dv, dt)
    ts, amps = np.array(ts), np.array(amps)
    rate_num = -np.polyfit(ts, np.log(amps), 1)[0]
    rows.append(dict(N=N, dt_over_tau=dt / tau, rate_numeric=rate_num, rate_analytic=rate_an,
                     rel_err=abs(rate_num - rate_an) / rate_an))
    print(rows[-1], flush=True)
res["c_bessel"] = rows

# ---------------- (a) Module 2 profile reconnection ----------------
m2 = np.load(os.path.join(OUT, "q_module2.npz"))
from scipy.interpolate import PchipInterpolator
qf = PchipInterpolator(m2["rho"], m2["q"])
rows = []
for N in (300, 600, 1200):
    g = Grid(float(m2["a_eq"]), N); r = g.r
    q = qf(r)
    psi = psi_from_q(r, q, B0=5.3, R0=6.2)
    T = 20 * (1 - (r / g.a)**2)**1.5 + 0.5
    I_before = 2 * np.pi * r * np.gradient(psi, r, edge_order=2) / MU0
    psi_n, T_n, info = kadomtsev(g, psi, T, 5.3, 6.2)
    I_after = 2 * np.pi * r * np.gradient(psi_n, r, edge_order=2) / MU0
    im = np.searchsorted(r, info["r_mix"]) - 2
    info.update(N=N, I_total_before_MA=I_before[-1] / 1e6, I_total_after_MA=I_after[-1] / 1e6,
                I_total_rel_err=float((I_after[-1] - I_before[-1]) / I_before[-1]),
                I_enclosed_just_inside_rmix_before_MA=I_before[im] / 1e6,
                I_enclosed_just_inside_rmix_after_MA=I_after[im] / 1e6,
                q0_post=float(q_of_psi(g, psi_n, 5.3, 6.2)[0]))
    rows.append(info); print(info, flush=True)
res["a_module2_reconnection"] = rows
json.dump(res, open(os.path.join(OUT, "validation.json"), "w"), indent=1)
