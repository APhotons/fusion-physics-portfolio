#!/usr/bin/env python3
"""
run_all.py : validations and the diocotron study for pic2d.py.

Usage
    python run_all.py                  # everything (about 10 minutes on a 2-core CPU)
    python run_all.py --only val       # validation runs (cold plasma and upper hybrid) + figures
    python run_all.py --only dio       # diocotron study: all runs, analysis, figures
    python run_all.py --only dio_gc    # (or dio_pic, dio_fine, dio_single) one piece of the study
    python run_all.py --only figs      # redo analysis and figures from saved data in data/
    python run_all.py --quick          # shorter runs for a smoke test

Raw data go to data/*.npz, every quoted number to results.json, figures to *.png.
The oblique two-stream functions (run_two_stream, gamma_kinetic) are kept for a later
study but are not called by this script.
"""
import argparse
import json
import os
import time

import numpy as np
from scipy.optimize import brentq, curve_fit
from scipy.special import wofz

import pic2d
from pic2d import Grid2D, PIC2D, GuidingCenter2D, lattice, mode_amplitude

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)
RES_PATH = os.path.join(HERE, "results.json")


def load_results():
    if os.path.exists(RES_PATH):
        with open(RES_PATH) as f:
            return json.load(f)
    return {}


def save_results(res):
    with open(RES_PATH, "w") as f:
        json.dump(res, f, indent=1, sort_keys=False)


def r(x, n=5):
    """Round for json output."""
    if x is None:
        return None
    return float(np.round(float(x), n))


# =====================================================================
# Frequency fitting helpers
# =====================================================================
def fit_cosine(t, s, omega_guess):
    """Fit s(t) = A cos(w t + p) + c; returns w and its 1 sigma error."""
    def f(t, A, w, p, c):
        return A * np.cos(w * t + p) + c
    A0 = 0.5 * (s.max() - s.min())
    p0 = [A0, omega_guess, 0.0, np.mean(s)]
    popt, pcov = curve_fit(f, t, s, p0=p0, maxfev=20000)
    # refine the phase guess if the first fit landed on a negative amplitude
    return popt, np.sqrt(np.diag(pcov))


def fft_peak(t, s):
    """Frequency of the largest spectral peak (parabolic interpolation, Hann window)."""
    s = s - s.mean()
    n = len(s)
    win = np.hanning(n)
    pad = 16 * n
    S = np.abs(np.fft.rfft(s * win, n=pad))
    f = np.fft.rfftfreq(pad, d=t[1] - t[0]) * 2 * np.pi
    i = np.argmax(S[1:]) + 1
    a, b, c = S[i - 1], S[i], S[i + 1]
    d = 0.5 * (a - c) / (a - 2 * b + c)
    return f[i] + d * (f[1] - f[0])


def grid_corrected_omega2(grid, m, n, wp2=1.0):
    """Cold-plasma omega^2 of the discrete scheme (principal alias only).

    omega^2 = wp^2 S(k)^2 (kappa . k) / K^2 with S the CIC shape factor.
    """
    kx = 2 * np.pi * m / grid.Lx
    ky = 2 * np.pi * n / grid.Ly
    dx, dy = grid.dx, grid.dy
    sinc = lambda u: np.sinc(u / np.pi)
    S = sinc(kx * dx / 2) ** 2 * sinc(ky * dy / 2) ** 2
    kap = np.array([np.sin(kx * dx) / dx, np.sin(ky * dy) / dy])
    K2 = (2 * np.sin(kx * dx / 2) / dx) ** 2 + (2 * np.sin(ky * dy / 2) / dy) ** 2
    return wp2 * S ** 2 * (kap[0] * kx + kap[1] * ky) / K2


def leapfrog_omega(omega, dt):
    """Frequency a leapfrog oscillator of true frequency omega produces."""
    return 2.0 / dt * np.arcsin(omega * dt / 2.0)


# =====================================================================
# VALIDATION (a) and (b): cold oscillations without and with B along z
# =====================================================================
VAL_MODES = [(1, 0), (1, 1), (2, 3)]


def run_cold_oscillation(B0z, quick=False, tmax=100.0, dt=0.05, nx=64, pside=4, eps=0.01):
    ny = nx
    L = 64.0                       # dx = 1 for nx = 64
    g = Grid2D(nx, ny, L, L)
    x, y = lattice(pside * nx, pside * ny, L, L)  # pside^2 particles per cell, quiet start
    x0, y0 = x.copy(), y.copy()
    xi_x = np.zeros_like(x)
    xi_y = np.zeros_like(x)
    for (m, n) in VAL_MODES:
        kx, ky = 2 * np.pi * m / L, 2 * np.pi * n / L
        k = np.hypot(kx, ky)
        A = eps / k
        ph = kx * x0 + ky * y0
        xi_x += A * (kx / k) * np.sin(ph)
        xi_y += A * (ky / k) * np.sin(ph)
    x, y = x0 + xi_x, y0 + xi_y
    # Pure upper-hybrid eigenmode: v(0) = omega_c z_hat x xi.  Without this the
    # displacement also excites the zero-frequency E x B (vortex) mode, a steady
    # sheared drift that is not part of the test (see writeup).
    vx0 = -B0z * xi_y
    vy0 = B0z * xi_x
    sim = PIC2D(g, dt, B0=(0.0, 0.0, B0z))
    sim.load(x, y, vx0, vy0, np.zeros_like(x))
    nsteps = int(round((tmax if not quick else 40.0) / dt))
    rec = {mn: [] for mn in VAL_MODES}
    Exk = np.fft.rfft2
    for it in range(nsteps):
        ex_k, ey_k = Exk(sim.Ex), Exk(sim.Ey)
        for (m, n) in VAL_MODES:
            kx, ky = 2 * np.pi * m / L, 2 * np.pi * n / L
            k = np.hypot(kx, ky)
            El = (kx * mode_amplitude(ex_k, g, m, n) + ky * mode_amplitude(ey_k, g, m, n)) / k
            rec[(m, n)].append(El)
        sim.step()
    h = {k: np.array(v) for k, v in sim.history.items()}
    sig = {mn: np.array(v) for mn, v in rec.items()}
    return g, h, sig


def analyse_cold(g, h, sig, B0z, dt):
    out = {"B0z_equals_omega_c": B0z, "modes": {}}
    t = h["t"]
    w_theory = np.sqrt(1.0 + B0z ** 2)
    for (m, n), z in sig.items():
        # project the complex amplitude onto its t = 0 phase -> real signal
        s = np.real(z * np.conj(z[0]) / np.abs(z[0]))
        popt, perr = fit_cosine(t, s, w_theory)
        w_fit, w_err = abs(popt[1]), perr[1]
        w_fft = fft_peak(t, s)
        w_grid = np.sqrt(grid_corrected_omega2(g, m, n) + B0z ** 2)
        k = np.hypot(2 * np.pi * m / g.Lx, 2 * np.pi * n / g.Ly)
        out["modes"][f"({m},{n})"] = {
            "k_lambda_unit": r(k, 5), "k_dx": r(k * g.dx, 4),
            "angle_deg": r(np.degrees(np.arctan2(n, m)), 2),
            "omega_fit": r(w_fit, 6), "omega_fit_err": r(w_err, 7),
            "omega_fft_peak": r(w_fft, 6),
            "omega_theory_continuum": r(w_theory, 6),
            "rel_error_vs_continuum_pct": r(100 * (w_fit / w_theory - 1), 4),
            "omega_theory_grid_and_leapfrog": r(leapfrog_omega(w_grid, dt), 6),
            "rel_error_vs_grid_theory_pct": r(100 * (w_fit / leapfrog_omega(w_grid, dt) - 1), 4),
        }
    te = h["TE"]
    out["energy"] = {
        "total_energy_initial": r(te[0], 8),
        "max_rel_change_total_energy": r(np.max(np.abs(te - te[0])) / te[0], 7),
        "field_energy_peak": r(h["FE"].max(), 8),
        "note": "cold plasma, so total energy is only the seeded perturbation energy",
    }
    return out


def validation(res, quick=False):
    dt = 0.05
    t0 = time.time()
    g, h, sig = run_cold_oscillation(0.0, quick=quick, dt=dt)
    np.savez(os.path.join(DATA, "val_plasma.npz"), t=h["t"], TE=h["TE"], KE=h["KE"], FE=h["FE"],
             Px=h["Px"], Py=h["Py"], **{f"m{m}_{n}": v for (m, n), v in sig.items()})
    res["validation_plasma_oscillation"] = analyse_cold(g, h, sig, 0.0, dt)
    res["validation_plasma_oscillation"].update({
        "grid": "64 x 64 cells, dx = 1, box 64 x 64", "particles": 65536,
        "loading": "quiet lattice, 16 per cell, cold, delta n / n = 0.01 per mode",
        "dt": dt, "t_max": float(h["t"][-1] + dt),
        "momentum_max_abs": r(np.max(np.hypot(h["Px"], h["Py"])), 10),
        "runtime_s": r(time.time() - t0, 1)})
    print("plasma oscillation done", time.time() - t0)
    uh = {}
    for wc in (0.5, 1.0, 2.0):
        t0 = time.time()
        g, h, sig = run_cold_oscillation(wc, quick=quick, dt=dt)
        np.savez(os.path.join(DATA, f"val_uh_{wc}.npz"), t=h["t"], TE=h["TE"], KE=h["KE"], FE=h["FE"],
                 **{f"m{m}_{n}": v for (m, n), v in sig.items()})
        a = analyse_cold(g, h, sig, wc, dt)
        a["runtime_s"] = r(time.time() - t0, 1)
        uh[f"wc_{wc}"] = a
        print("UH", wc, "done", time.time() - t0)
    res["validation_upper_hybrid"] = uh
    res["validation_upper_hybrid"]["setup"] = (
        "same quiet cold plasma, B0 along z, k in the x-y plane so k is perpendicular to B; "
        "theory omega_UH = sqrt(omega_p^2 + omega_c^2)")
    save_results(res)



# =====================================================================
# STUDY 1: oblique two-stream instability in 2D
# =====================================================================
TS = dict(v0=8.0, vth=1.0, u=0.2, nx=256, npc=16, dt=0.1, tmax=60.0,
          mmax=8, nmax=12, snap_times=(0.0, 20.0, 26.0, 32.0, 44.0, 60.0))


def ts_box(p=TS):
    L = 2 * np.pi * p["v0"] / p["u"]     # so that k1 * v0 = u
    return L


def gamma_cold_symmetric(kpar_v0):
    """Cold symmetric two-stream, each beam omega_p^2 / 2, beams at +-v0 x_hat.

    1 = (1/2) [1/(w - a)^2 + 1/(w + a)^2],  a = k.v0 = kx v0  (omega_p = 1)
    gives w^2 = a^2 + 1/2 - (1/2) sqrt(8 a^2 + 1); growth when w^2 < 0.
    """
    a2 = np.asarray(kpar_v0, dtype=float) ** 2
    w2 = a2 + 0.5 - 0.5 * np.sqrt(8 * a2 + 1)
    return np.sqrt(np.clip(-w2, 0, None))


def Zfun(z):
    return 1j * np.sqrt(np.pi) * wofz(z)


def eps_kinetic(gam, kx, ky, v0, vth):
    """Electrostatic dielectric for two drifting isotropic Maxwellians at w = i gam."""
    k = np.hypot(kx, ky)
    tot = 1.0 + 0j
    for s in (+1, -1):
        zeta = (1j * gam - kx * s * v0) / (np.sqrt(2) * k * vth)
        tot += (0.5 / (k * vth) ** 2) * (1 + zeta * Zfun(zeta))
    return tot


def gamma_kinetic(kx, ky, v0, vth):
    """Purely growing root (Re w = 0 by symmetry) of the kinetic dispersion relation."""
    if kx == 0 and ky == 0:
        return 0.0
    f = lambda g: eps_kinetic(g, kx, ky, v0, vth).real
    lo, hi = 1e-6, 1.0
    if f(lo) * f(hi) > 0:
        return 0.0
    return brentq(f, lo, hi, xtol=1e-10)


def run_two_stream(seed, quick=False, p=TS):
    rng = np.random.default_rng(seed)
    L = ts_box(p)
    nx = p["nx"] if not quick else 128
    g = Grid2D(nx, nx, L, L)
    N = p["npc"] * nx * nx
    x = rng.uniform(0, L, N)
    y = rng.uniform(0, L, N)
    sgn = np.where(np.arange(N) % 2 == 0, 1.0, -1.0)
    vx = sgn * p["v0"] + p["vth"] * rng.standard_normal(N)
    vy = p["vth"] * rng.standard_normal(N)
    vz = p["vth"] * rng.standard_normal(N)
    sim = PIC2D(g, p["dt"])
    sim.load(x, y, vx, vy, vz)
    nsteps = int(round((p["tmax"] if not quick else 40.0) / p["dt"]))
    M = np.arange(0, p["mmax"] + 1)
    Nn = np.arange(-p["nmax"], p["nmax"] + 1)
    modes = np.zeros((nsteps, len(M), len(Nn)), dtype=complex)
    snaps, ps = {}, {}
    sub = rng.choice(N, size=60000, replace=False)
    snap_steps = {int(round(ts / p["dt"])): ts for ts in p["snap_times"]}
    t0 = time.time()
    for it in range(nsteps + 1):
        if it in snap_steps:
            ts = snap_steps[it]
            snaps[ts] = sim.density().astype(np.float32)
            ps[ts] = np.stack([sim.x[sub], sim.vx[sub], sim.y[sub]]).astype(np.float32)
        if it == nsteps:
            break
        for a, m in enumerate(M):
            for b, n in enumerate(Nn):
                modes[it, a, b] = mode_amplitude(sim.phi_k, g, m, n)
        sim.step()
        if it % 100 == 0:
            print(f"  two-stream seed {seed} step {it}/{nsteps}  {time.time() - t0:.0f}s", flush=True)
    h = {k: np.array(v) for k, v in sim.history.items()}
    out = os.path.join(DATA, f"ts_seed{seed}.npz")
    np.savez_compressed(out, t=h["t"], KE=h["KE"], FE=h["FE"], TE=h["TE"], Px=h["Px"], Py=h["Py"],
                        modes=modes, M=M, Nn=Nn, L=L, nx=nx, N=N,
                        snap_t=np.array(sorted(snaps)), snaps=np.array([snaps[k] for k in sorted(snaps)]),
                        ps=np.array([ps[k] for k in sorted(ps)]), runtime=time.time() - t0)
    return out


# =====================================================================
# STUDY 2: diocotron instability of a magnetized electron strip
# =====================================================================
DIO = dict(a=8.0, Lx=512.0, Ly=256.0, nx=512, ny=256, ppc_side=4, eps=1e-3, mseed=8,
           dt_gc=0.05, tmax_gc=70.0, wc_pic=5.0, dt_pic=0.1, tmax_pic_wD=60.0,
           snap_wD=(0.0, 20.0, 28.0, 34.0, 42.0, 55.0, 70.0))


DIO_FINE = dict(DIO, nx=1024, ny=512, tmax_gc=40.0, dt_gc=0.025)


def diocotron_gamma(k, a, Ly=None, wD=1.0):
    """Growth rate of the planar diocotron (Rayleigh vorticity-strip) mode.

    Strip |y| < a of uniform excess density (vorticity omega_D inside).
    Ly=None: classic infinite-domain result
        gamma^2 = (omega_D^2 / 4) [exp(-4 k a) - (1 - 2 k a)^2].
    Ly given: same two-interface edge-wave problem in a y-periodic box of
    period Ly with a uniform neutralizing background (periodic Green function).
    """
    if Ly is None:
        g2 = 0.25 * wD ** 2 * (np.exp(-4 * k * a) - (1 - 2 * k * a) ** 2)
        return float(np.sqrt(max(g2, 0.0)))
    G = lambda d: -np.cosh(k * (Ly / 2 - abs(d))) / (2 * k * np.sinh(k * Ly / 2))
    U = a * wD * (1 - 2 * a / Ly)
    yi, Di, Ui = (a, -a), (-wD, wD), (-U, U)
    M = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            M[i, j] = k * Di[j] * G(yi[i] - yi[j]) + (k * Ui[i] if i == j else 0.0)
    ev = np.linalg.eigvals(M)
    return float(max(ev.imag.max(), 0.0))


def strip_particles(p, rng):
    """Quiet-start lattice inside the strip, columns shifted by the seed eta(x)."""
    a, Lx, Ly = p["a"], p["Lx"], p["Ly"]
    dx = Lx / p["nx"]
    dy = Ly / p["ny"]
    ncol = int(p["ppc_side"] * p["nx"])
    nrow = int(round(p["ppc_side"] * 2 * a / dy))
    x, y = lattice(ncol, nrow, Lx, Ly, ylo=Ly / 2 - a, yhi=Ly / 2 + a)
    phases = rng.uniform(0, 2 * np.pi, p["mseed"])
    eta = np.zeros_like(x)
    for m in p.get("seed_modes", range(1, p["mseed"] + 1)):
        eta += p["eps"] * a * np.cos(2 * np.pi * m * x / Lx + phases[m - 1])
    y = y + eta
    weight = 1.0 * (2 * a * Lx) / x.size          # strip density n_s = 1
    return x, y, weight


def edge_mode_amplitudes(n, p, mmax=12):
    """eta_m = (1/n_s) integral |n_m(y)| dy, the edge displacement of mode m."""
    nk = np.fft.rfft(n, axis=0) / n.shape[0]
    dy = p["Ly"] / p["ny"]
    return 2 * np.sum(np.abs(nk[1:mmax + 1, :]), axis=1) * dy / 2.0


def run_diocotron(mode="gc", quick=False, p=DIO, tag=""):
    rng = np.random.default_rng(7)
    g = Grid2D(p["nx"], p["ny"], p["Lx"], p["Ly"])
    x, y, w = strip_particles(p, rng)
    t0 = time.time()
    if mode == "gc":
        dt, B0 = p["dt_gc"], 1.0
        wD = 1.0
        sim = GuidingCenter2D(g, dt, B0=B0)
        sim.load(x, y, w)
        tmax = p["tmax_gc"] if not quick else 40.0
    else:
        dt, B0 = p["dt_pic"], p["wc_pic"]
        wD = 1.0 / B0                               # omega_p,s^2 / omega_c with n_s = 1
        sim = PIC2D(g, dt, B0=(0.0, 0.0, B0))
        sim.load(x, y, np.zeros_like(x), np.zeros_like(x), np.zeros_like(x), weight=w)
        # replace the zero velocities by the exact planar E x B equilibrium drift
        sim.vx = sim.Eyp / B0
        sim.vy = -sim.Exp / B0
        sim.vz = np.zeros_like(sim.vx)
        sim._push_v(-0.5 * dt)
        sim.ke_half_prev = sim._ke()
        tmax = (p["tmax_pic_wD"] if not quick else 40.0) / wD
    nsteps = int(round(tmax / dt))
    amps, ts = [], []
    snaps = {}
    snap_steps = {int(round(s / wD / dt)): s for s in p["snap_wD"]}
    web = []
    web_every = max(1, int(round(1.0 / wD / dt)))      # one frame per 1/omega_D
    for it in range(nsteps + 1):
        n = sim.density()
        amps.append(edge_mode_amplitudes(n, p))
        ts.append(sim.t)
        if it in snap_steps:
            snaps[snap_steps[it]] = n.astype(np.float32)
        if it % web_every == 0:
            web.append(n.reshape(p["nx"] // 8, 8, p["ny"] // 8, 8).mean(axis=(1, 3)).astype(np.float32))
        if it == nsteps:
            break
        sim.step()
        if it % 500 == 0:
            print(f"  diocotron {mode} step {it}/{nsteps} {time.time() - t0:.0f}s", flush=True)
    h = {k: np.array(v) for k, v in sim.history.items()}
    out = os.path.join(DATA, f"dio_{mode}{tag}.npz")
    np.savez_compressed(out, t=np.array(ts), amps=np.array(amps), wD=wD, B0=B0, dt=dt,
                        hist_t=h["t"], FE=h["FE"], TE=h.get("TE", h["FE"]), KE=h.get("KE", np.zeros(1)),
                        Ycm=h.get("Ycm", np.zeros(1)), Px=h.get("Px", np.zeros(1)), Py=h.get("Py", np.zeros(1)),
                        snap_t=np.array(sorted(snaps)), snaps=np.array([snaps[k] for k in sorted(snaps)]),
                        web=np.array(web), web_dt=web_every * dt * wD, N=x.size,
                        runtime=time.time() - t0)
    return out


# =====================================================================
# FIGURES
# =====================================================================
C = dict(blue="#257de0", orange="#f47230", aqua="#00b894", yellow="#f2a600",
         magenta="#ee7fac", green="#008a17", violet="#6a4ce2", red="#ec4647",
         ink="#191919", ink2="#666666", grid="#e3e3e3")


def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "axes.edgecolor": C["ink2"], "axes.labelcolor": C["ink"], "text.color": C["ink"],
        "xtick.color": C["ink2"], "ytick.color": C["ink2"], "axes.grid": True,
        "grid.color": C["grid"], "grid.linewidth": 0.8, "font.size": 10,
        "axes.titlesize": 11, "axes.titleweight": "bold", "legend.frameon": False,
        "lines.linewidth": 1.6, "axes.spines.top": False, "axes.spines.right": False,
    })
    return plt


def fig_validation(res):
    plt = style()
    d = np.load(os.path.join(DATA, "val_plasma.npz"))
    v = res["validation_plasma_oscillation"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    cols = [C["blue"], C["orange"], C["aqua"]]
    t = d["t"]
    for (m, n), c in zip(VAL_MODES, cols):
        z = d[f"m{m}_{n}"]
        s = np.real(z * np.conj(z[0]) / np.abs(z[0]))
        s = s / np.abs(s).max()
        mm = v["modes"][f"({m},{n})"]
        ax[0].plot(t, s, color=c, lw=1.2,
                   label=f"mode ({m},{n}), k dx = {mm['k_dx']:.2f}: omega = {mm['omega_fit']:.4f}")
    ax[0].set_xlim(0, 30)
    ax[0].set_xlabel("time  t omega_p")
    ax[0].set_ylabel("longitudinal E of the mode (normalized)")
    ax[0].set_title("(a) cold plasma oscillation, B = 0")
    ax[0].legend(loc="lower left", fontsize=8)
    names = [f"({m},{n})" for (m, n) in VAL_MODES]
    e_cont = [v["modes"][k]["rel_error_vs_continuum_pct"] for k in names]
    e_grid = [v["modes"][k]["rel_error_vs_grid_theory_pct"] for k in names]
    xs = np.arange(len(names))
    ax[1].axhspan(-1, 1, color=C["grid"], alpha=0.6, lw=0, label="1% target band")
    ax[1].plot(xs - 0.08, e_cont, "o", ms=9, color=C["blue"], label="vs omega_p (continuum)")
    ax[1].plot(xs + 0.08, e_grid, "s", ms=8, color=C["orange"], label="vs discrete-scheme theory")
    ax[1].axhline(0, color=C["ink2"], lw=0.8)
    ax[1].set_xticks(xs)
    ax[1].set_xticklabels([f"{k}\nk dx={v['modes'][k]['k_dx']:.2f}" for k in names])
    ax[1].set_ylabel("frequency error  (%)")
    ax[1].set_ylim(-1.8, 1.2)
    ax[1].set_title("(b) measured omega vs theory")
    ax[1].legend(loc="lower left", fontsize=8)
    te = d["TE"]
    ax[2].plot(t, 100 * (te / te[0] - 1), color=C["blue"])
    ax[2].set_xlabel("time  t omega_p")
    ax[2].set_ylabel("total energy change  (%)")
    ax[2].set_title("(c) energy conservation, B = 0")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "validation_plasma_oscillation.png"), dpi=150)
    plt.close(fig)

    # ---------------- upper hybrid
    uh = res["validation_upper_hybrid"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    wcs = [0.5, 1.0, 2.0]
    wgrid = np.linspace(0, 2.3, 200)
    ax[0].plot(wgrid, np.sqrt(1 + wgrid ** 2), color=C["ink2"], lw=1.2,
               label="theory sqrt(omega_p^2 + omega_c^2)")
    mk = ["o", "s", "^"]
    for j, (k, c) in enumerate(zip(names, cols)):
        ws = [uh[f"wc_{w}"]["modes"][k]["omega_fit"] for w in wcs]
        ax[0].plot(np.array(wcs) + (j - 1) * 0.02, ws, mk[j], ms=8, color=c, label=f"PIC mode {k}",
                   mec="white", mew=1)
    ax[0].set_xlabel("omega_c / omega_p")
    ax[0].set_ylabel("measured oscillation frequency / omega_p")
    ax[0].set_title("(a) upper hybrid frequency, k perpendicular to B")
    ax[0].legend(fontsize=8, loc="upper left")
    ax[1].axhspan(-2, 2, color=C["grid"], alpha=0.6, lw=0, label="2% target band")
    for j, (k, c) in enumerate(zip(names, cols)):
        er = [uh[f"wc_{w}"]["modes"][k]["rel_error_vs_continuum_pct"] for w in wcs]
        ax[1].plot(np.array(wcs) + (j - 1) * 0.03, er, mk[j] + "-", ms=8, color=c, label=f"mode {k}")
    ax[1].axhline(0, color=C["ink2"], lw=0.8)
    ax[1].set_ylim(-2.5, 1.0)
    ax[1].set_xlabel("omega_c / omega_p")
    ax[1].set_ylabel("error vs sqrt(1 + (omega_c/omega_p)^2)  (%)")
    ax[1].set_title("(b) frequency error")
    ax[1].legend(fontsize=8, loc="lower right")
    for w, c in zip(wcs, cols):
        dd = np.load(os.path.join(DATA, f"val_uh_{w}.npz"))
        ax[2].plot(dd["t"], 100 * (dd["TE"] / dd["TE"][0] - 1), color=c, label=f"omega_c = {w}")
    ax[2].set_xlabel("time  t omega_p")
    ax[2].set_ylabel("total energy change  (%)")
    ax[2].set_title("(c) energy, three seeded modes together")
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "validation_upper_hybrid.png"), dpi=150)
    plt.close(fig)


# =====================================================================
# DIOCOTRON ANALYSIS AND FIGURES
# =====================================================================
DIO_WINDOWS = ((4.0, 16.0), (6.0, 20.0))   # fit windows in t omega_D; first is the main one
DIO_MODES = range(1, 9)


def fit_growth(t, amp, win):
    sel = (t >= win[0]) & (t <= win[1])
    c, cov = np.polyfit(t[sel], np.log(amp[sel]), 1, cov=True)
    return c[0], np.sqrt(cov[0, 0])


def fit_growth_two_root(t, amp, g0):
    """Fit |c+ e^{gamma t} + c- e^{-gamma t}| (growing plus decaying eigenmode) to the amplitude.

    The seeded ripple is not a pure eigenmode, so early on it is a mix of the growing and the
    decaying root (the strip has Re omega = 0 in its own frame).  Fitting A^2 = P e^{2 g t} +
    Q e^{-2 g t} + R removes that start-up transient from the measured gamma.
    """
    f = lambda t, P, Q, R_, g: 0.5 * np.log(np.abs(P * np.exp(2 * g * t) + Q * np.exp(-2 * g * t) + R_))
    a0 = amp[0] ** 2
    popt, pcov = curve_fit(f, t, np.log(amp), p0=[a0 / 2, a0 / 4, a0 / 4, g0], maxfev=50000)
    return popt[3], np.sqrt(pcov[3, 3])


LIN_THRESH = 0.01     # linear phase ends when the largest edge ripple reaches 1% of a


def analyse_diocotron(res):
    p = DIO
    out = {"setup": (f"electron strip |y - Ly/2| < a, a = {p['a']}, uniform density n_s = 1 inside, "
                     f"box {p['Lx']:.0f} x {p['Ly']:.0f} ({p['nx']} x {p['ny']} cells, dx = 1), "
                     f"B0 along z, quiet lattice 16 particles per cell, edge rippled with modes m = 1..{p['mseed']} "
                     f"at eta = {p['eps']} a each, random phases, neutralizing uniform background (k = 0 dropped)"),
           "theory": "gamma(k) from the two-interface (Rayleigh vorticity strip) model; 'periodic' includes the "
                     "y-periodic box and the uniform background, 'infinite' is exp(-4ka) - (1-2ka)^2 over 4",
           "fit_windows_t_omegaD": [list(w) for w in DIO_WINDOWS]}
    for mode in ("gc", "pic"):
        d = np.load(os.path.join(DATA, f"dio_{mode}.npz"))
        t = d["t"] * float(d["wD"])
        A = d["amps"]
        rows = {}
        for m in DIO_MODES:
            k = 2 * np.pi * m / p["Lx"]
            gth = diocotron_gamma(k, p["a"], Ly=p["Ly"])
            ginf = diocotron_gamma(k, p["a"])
            g1, e1 = fit_growth(t, A[:, m - 1], DIO_WINDOWS[0])
            g2, _ = fit_growth(t, A[:, m - 1], DIO_WINDOWS[1])
            row = {"k_a": r(k * p["a"], 4), "gamma_theory_periodic": r(gth, 5),
                   "gamma_theory_infinite": r(ginf, 5),
                   "gamma_fit": r(g1, 5), "gamma_fit_stat_err": r(e1, 6),
                   "gamma_fit_window2": r(g2, 5)}
            if gth > 0.02:
                row["rel_error_vs_periodic_theory_pct"] = r(100 * (g1 / gth - 1), 2)
            iend = int(np.argmax(A[:, :8].max(axis=1) > LIN_THRESH * p["a"]))
            g3, e3 = fit_growth_two_root(t[:iend], A[:iend, m - 1], max(gth, 0.05))
            row["gamma_two_root_fit"] = r(g3, 5)
            row["gamma_two_root_fit_stat_err"] = r(e3, 6)
            row["two_root_fit_t_end_omegaD"] = r(t[iend], 2)
            if gth > 0.02:
                row["two_root_rel_error_pct"] = r(100 * (g3 / gth - 1), 2)
            rows[str(m)] = row
        te = d["TE"]
        o = {"modes": rows, "omega_c": float(d["B0"]), "omega_D": float(d["wD"]),
             "dt_times_omegaD": r(float(d["dt"]) * float(d["wD"]), 4),
             "particles": int(d["N"]), "runtime_s": r(float(d["runtime"]), 1),
             "t_end_omegaD": r(t[-1], 2)}
        if mode == "gc":
            o["max_rel_change_field_energy"] = r(np.max(np.abs(te - te[0])) / te[0], 7)
            o["energy_note"] = "in the guiding-center model the electrostatic energy is the conserved quantity"
        else:
            o["max_rel_change_total_energy"] = r(np.max(np.abs(te - te[0])) / te[0], 7)
            o["kinetic_energy_start_end"] = [r(d["KE"][0], 2), r(d["KE"][-1], 2)]
        # fastest measured mode and saturation
        ms = [m for m in DIO_MODES if diocotron_gamma(2 * np.pi * m / p["Lx"], p["a"], Ly=p["Ly"]) > 0]
        best = max(ms, key=lambda m: rows[str(m)]["gamma_fit"])
        o["fastest_mode_measured"] = best
        tot = np.sqrt(np.sum(A[:, :12] ** 2, axis=1))
        i_sat = int(np.argmax(A[:, best - 1]))
        first_peak = i_sat
        # first local max of the fastest mode after it exceeds 1 (edge ripple of order 1 cell)
        a_b = A[:, best - 1]
        for i in range(1, len(a_b) - 1):
            if a_b[i] > 1.0 and a_b[i] >= a_b[i - 1] and a_b[i] >= a_b[i + 1]:
                first_peak = i
                break
        o["fastest_mode_first_peak_t_omegaD"] = r(t[first_peak], 2)
        o["fastest_mode_first_peak_amp_over_a"] = r(a_b[first_peak] / p["a"], 3)
        o["amp_growth_factor_fastest_mode"] = r(a_b[first_peak] / a_b[0], 1)
        out[mode] = o
    # ---- single-mode seeds (m = 1, 2, 7) and the half-cell-size resolution check
    single = {}
    for m in (1, 2, 7):
        fn = os.path.join(DATA, f"dio_gc_m{m}.npz")
        if not os.path.exists(fn):
            continue
        d = np.load(fn)
        t, A = d["t"], d["amps"]
        k = 2 * np.pi * m / p["Lx"]
        gth = diocotron_gamma(k, p["a"], Ly=p["Ly"])
        a = A[:, m - 1]
        iend = int(np.argmax(a > 2 * LIN_THRESH * p["a"])) or len(a)
        row = {"k_a": r(k * p["a"], 4), "gamma_theory_periodic": r(gth, 5),
               "fit_t_end_omegaD": r(t[iend - 1], 2), "amp_over_a_start": r(a[0] / p["a"], 5),
               "amp_over_a_end_of_run": r(a[-1] / p["a"], 5), "amp_over_a_max": r(a.max() / p["a"], 5),
               "t_end_omegaD": r(t[-1], 1)}
        if gth > 0:
            g3, e3 = fit_growth_two_root(t[:iend], a[:iend], gth)
            row.update(gamma_two_root_fit=r(g3, 5), gamma_two_root_fit_stat_err=r(e3, 6),
                       two_root_rel_error_pct=r(100 * (g3 / gth - 1), 2))
        else:
            # beyond the sharp-edge cutoff: report the late-time slope of ln(amplitude)
            # (after t ~ 50 other modes grown from round-off noise feed it nonlinearly, so stop at 50)
            sel = (t >= 15) & (t <= 50)
            row["slope_ln_amp_t15_to_50"] = r(np.polyfit(t[sel], np.log(a[sel]), 1)[0], 5)
            sel = (t >= 10) & (t <= 50)
            row["amp_over_a_min_t10_to_50"] = r(a[sel].min() / p["a"], 5)
            row["amp_over_a_max_t10_to_50"] = r(a[sel].max() / p["a"], 5)
            row["max_other_mode_amp_over_a_at_t50"] = r(np.delete(A[np.argmin(np.abs(t - 50))], m - 1).max() / p["a"], 6)
        single[str(m)] = row
    for m in single:
        single[m]["runtime_s"] = r(float(np.load(os.path.join(DATA, f"dio_gc_m{m}.npz"))["runtime"]), 1)
    out["gc_single_mode"] = single
    gk = lambda ka: diocotron_gamma(ka / p["a"], p["a"], Ly=p["Ly"])
    ka = np.linspace(0.3, 0.55, 2501)
    gv = np.array([gk(x) for x in ka])
    kc = np.linspace(0.6, 0.7, 10001)
    gc_ = np.array([gk(x) for x in kc])
    out["theory_periodic_peak_ka"] = r(ka[np.argmax(gv)], 4)
    out["theory_periodic_peak_gamma"] = r(gv.max(), 5)
    out["theory_periodic_cutoff_ka"] = r(kc[np.argmax(gc_ == 0)], 4)
    out["infinite_over_periodic_theory_m1"] = r(diocotron_gamma(2 * np.pi / p["Lx"], p["a"]) /
                                                diocotron_gamma(2 * np.pi / p["Lx"], p["a"], Ly=p["Ly"]), 4)
    out["infinite_over_periodic_theory_m6"] = r(diocotron_gamma(12 * np.pi / p["Lx"], p["a"]) /
                                                diocotron_gamma(12 * np.pi / p["Lx"], p["a"], Ly=p["Ly"]), 4)
    fn = os.path.join(DATA, "dio_gc_fine.npz")
    if os.path.exists(fn):
        d = np.load(fn)
        t, A = d["t"], d["amps"]
        iend = int(np.argmax(A[:, :8].max(axis=1) > LIN_THRESH * p["a"]))
        rows = {}
        for m in range(3, 7):
            k = 2 * np.pi * m / p["Lx"]
            gth = diocotron_gamma(k, p["a"], Ly=p["Ly"])
            g3, e3 = fit_growth_two_root(t[:iend], A[:iend, m - 1], gth)
            rows[str(m)] = {"gamma_two_root_fit": r(g3, 5), "two_root_rel_error_pct": r(100 * (g3 / gth - 1), 2),
                            "coarse_two_root_fit": out["gc"]["modes"][str(m)]["gamma_two_root_fit"]}
        out["gc_fine_resolution"] = {"grid": f"{DIO_FINE['nx']} x {DIO_FINE['ny']}, dx = 0.5, dt omega_D = "
                                             f"{DIO_FINE['dt_gc']}", "particles": int(d["N"]),
                                     "runtime_s": r(float(d["runtime"]), 1), "modes": rows}
    gc, pic = out["gc"]["modes"], out["pic"]["modes"]
    unstable = [m for m in DIO_MODES if "rel_error_vs_periodic_theory_pct" in gc[str(m)]]
    out["summary"] = {
        "unstable_modes_theory": unstable,
        "gc_mean_abs_err_pct": r(np.mean([abs(gc[str(m)]["rel_error_vs_periodic_theory_pct"]) for m in unstable]), 2),
        "pic_mean_abs_err_pct": r(np.mean([abs(pic[str(m)]["rel_error_vs_periodic_theory_pct"]) for m in unstable]), 2),
        "gc_max_abs_err_pct": r(np.max([abs(gc[str(m)]["rel_error_vs_periodic_theory_pct"]) for m in unstable]), 2),
        "pic_max_abs_err_pct": r(np.max([abs(pic[str(m)]["rel_error_vs_periodic_theory_pct"]) for m in unstable]), 2),
        "pic_vs_gc_mean_abs_diff_pct": r(np.mean([abs(pic[str(m)]["gamma_fit"] / gc[str(m)]["gamma_fit"] - 1) * 100
                                                  for m in unstable]), 2),
    }
    well = [3, 4, 5, 6]
    for mode in ("gc", "pic"):
        e = [abs(out[mode]["modes"][str(m)]["two_root_rel_error_pct"]) for m in well]
        out["summary"][f"{mode}_two_root_mean_abs_err_pct_m3to6"] = r(np.mean(e), 2)
        out["summary"][f"{mode}_two_root_max_abs_err_pct_m3to6"] = r(np.max(e), 2)
    res["study_diocotron"] = out
    save_results(res)
    return out


def fig_diocotron(res):
    plt = style()
    p = DIO
    out = res["study_diocotron"]
    cols = [C["blue"], C["orange"], C["aqua"], C["yellow"], C["magenta"], C["green"], C["violet"], C["red"]]
    # ---- growth curves
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    for a_, mode, ttl in ((ax[0], "gc", "(a) guiding-center model (E x B drift only)"),
                          (ax[1], "pic", "(b) full PIC with Boris push, omega_c = 5 omega_p")):
        d = np.load(os.path.join(DATA, f"dio_{mode}.npz"))
        t = d["t"] * float(d["wD"])
        for m in range(1, 7):
            A = d["amps"][:, m - 1] / p["a"]
            a_.semilogy(t, A, color=cols[m - 1], lw=1.4, label=f"m = {m}")
            row = out[mode]["modes"][str(m)]
            w = DIO_WINDOWS[0]
            tt = np.linspace(w[0], w[1] + 8, 20)
            sel = np.argmin(np.abs(t - w[0]))
            a_.semilogy(tt, A[sel] * np.exp(row["gamma_theory_periodic"] * (tt - w[0])), ":",
                        color=cols[m - 1], lw=1.2)
        a_.axvspan(*DIO_WINDOWS[0], color=C["grid"], alpha=0.5, lw=0)
        a_.set_xlabel("time  t omega_D")
        a_.set_title(ttl)
        a_.set_xlim(0, 60)
    ax[0].set_ylabel("edge ripple amplitude  eta_m / a")
    ax[0].legend(fontsize=8, ncol=2, loc="upper left", title="solid: simulation, dotted: theory slope", title_fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "diocotron_growth.png"), dpi=150)
    plt.close(fig)

    # ---- growth rate vs k a
    fig, ax = plt.subplots(figsize=(8, 5.4))
    ka = np.linspace(0.01, 0.8, 300)
    ax.plot(ka, [diocotron_gamma(x / p["a"], p["a"], Ly=p["Ly"]) for x in ka], color=C["ink"], lw=1.6,
            label=f"theory, periodic box (Ly = {p['Ly']:.0f})")
    ax.plot(ka, [diocotron_gamma(x / p["a"], p["a"]) for x in ka], "--", color=C["ink2"], lw=1.2,
            label="theory, infinite plane")
    ms = list(range(1, 9))
    for mode, mk, c, lab in (("gc", "o", C["blue"], "guiding-center PIC"), ("pic", "s", C["orange"], "full PIC, omega_c = 5")):
        rows = out[mode]["modes"]
        off = -0.007 if mode == "gc" else 0.007
        m6 = [m for m in ms if m <= 6]
        x = np.array([rows[str(m)]["k_a"] for m in m6]) + off
        ax.plot(x, [rows[str(m)]["gamma_fit"] for m in m6], mk, ms=6, mfc="none", mec=c, mew=1.0,
                label=f"{lab}: simple exponential fit, t omega_D in [4, 16]")
        well = [3, 4, 5, 6]
        ax.errorbar(np.array([rows[str(m)]["k_a"] for m in well]) + off,
                    [rows[str(m)]["gamma_two_root_fit"] for m in well],
                    yerr=[rows[str(m)]["gamma_two_root_fit_stat_err"] for m in well],
                    fmt=mk, ms=7, color=c, mec="white", mew=1, label=f"{lab}: growing + decaying root fit")
    sg = out.get("gc_single_mode", {})
    xs = [sg[k]["k_a"] for k in ("1", "2") if k in sg]
    ys = [sg[k]["gamma_two_root_fit"] for k in ("1", "2") if k in sg]
    if xs:
        ax.plot(xs, ys, "^", ms=8, color=C["violet"], mec="white", mew=1,
                label="guiding center, one mode seeded alone")
    if "7" in sg:
        r7 = sg["7"]
        ax.plot([r7["k_a"]], [r7["slope_ln_amp_t15_to_50"]], "^", ms=8, color=C["violet"], mec="white", mew=1)
        ax.annotate(f"m = 7 alone: ripple stays between\n{r7['amp_over_a_min_t10_to_50']:.4f} a and "
                    f"{r7['amp_over_a_max_t10_to_50']:.4f} a\nfor t omega_D = 10 to 50 (no growth)",
                    xy=(r7["k_a"], r7["slope_ln_amp_t15_to_50"]), xytext=(0.62, 0.085), fontsize=7.5,
                    arrowprops=dict(arrowstyle="-", color=C["ink2"], lw=0.8))
    ax.axhline(0, color=C["ink2"], lw=0.8)
    ax.set_xlabel("k a  (k = 2 pi m / Lx, a = strip half width)")
    ax.set_ylabel("growth rate  gamma / omega_D")
    ax.set_title("Diocotron growth rate vs wavenumber")
    ax.legend(fontsize=7, loc="lower center")
    ax.set_ylim(-0.03, 0.23)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "diocotron_growth_rate_vs_k.png"), dpi=150)
    plt.close(fig)

    # ---- density snapshots (guiding center)
    d = np.load(os.path.join(DATA, "dio_gc.npz"))
    st, sn = d["snap_t"], d["snaps"]
    pick = [0.0, 20.0, 34.0, 42.0, 55.0, 70.0]
    fig, ax = plt.subplots(len(pick), 1, figsize=(10, 9.5), sharex=True)
    j0, j1 = int(p["ny"] / 2 - 48), int(p["ny"] / 2 + 48)
    for a_, tp in zip(ax, pick):
        i = int(np.argmin(np.abs(st - tp)))
        im = a_.imshow(sn[i][:, j0:j1].T, origin="lower", cmap="Blues", vmin=0, vmax=1.6, aspect="auto",
                       extent=(0, p["Lx"], j0 - p["ny"] / 2, j1 - p["ny"] / 2))
        a_.set_ylabel("y - Ly/2")
        a_.grid(False)
        a_.text(4, 36, f"t omega_D = {st[i]:.0f}", fontsize=9, color=C["ink"],
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8))
    ax[-1].set_xlabel("x  (grid cells)")
    ax[0].set_title("Electron density of the strip (guiding-center run): ripples grow and roll up into vortices")
    fig.colorbar(im, ax=ax, shrink=0.6, label="electron density  n / n_s")
    fig.savefig(os.path.join(HERE, "diocotron_density_snapshots.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- conservation
    fig, ax = plt.subplots(figsize=(7, 4))
    g = np.load(os.path.join(DATA, "dio_gc.npz"))
    q = np.load(os.path.join(DATA, "dio_pic.npz"))
    ax.plot(g["hist_t"] * float(g["wD"]), 100 * (g["FE"] / g["FE"][0] - 1), color=C["blue"],
            label="guiding center: field energy")
    ax.plot(q["hist_t"] * float(q["wD"]), 100 * (q["TE"] / q["TE"][0] - 1), color=C["orange"],
            label="full PIC: field + kinetic energy")
    ax.set_xlabel("time  t omega_D")
    ax.set_ylabel("energy change  (%)")
    ax.set_title("Energy conservation through the instability")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "diocotron_energy.png"), dpi=150)
    plt.close(fig)


# =====================================================================
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="all")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    res = load_results()
    if args.only in ("all", "val"):
        validation(res, quick=args.quick)
    if args.only in ("all", "dio", "dio_gc"):
        run_diocotron("gc", quick=args.quick)
    if args.only in ("all", "dio", "dio_pic"):
        run_diocotron("pic", quick=args.quick)
    if args.only in ("all", "dio", "dio_fine"):
        # resolution check: half the cell size, same box, 4x the particles, linear phase only
        run_diocotron("gc", quick=args.quick, p=DIO_FINE, tag="_fine")
    if args.only in ("all", "dio", "dio_single"):
        # single-mode seeds: slow modes m = 1, 2 measured without nonlinear feeding from m = 4, 5,
        # and m = 7 (beyond the sharp-edge cutoff) to check whether it is really unstable
        for m in (1, 2, 7):
            run_diocotron("gc", quick=args.quick, p=dict(DIO, seed_modes=[m], tmax_gc=80.0), tag=f"_m{m}")
    if args.only in ("all", "dio", "dio_pic", "dio_gc", "dio_fine", "dio_single", "analyse", "figs"):
        res = load_results()
        if "val" == args.only or os.path.exists(os.path.join(DATA, "dio_pic.npz")):
            analyse_diocotron(res)
    if args.only in ("all", "val", "figs"):
        fig_validation(res)
    if args.only in ("all", "dio", "analyse", "figs"):
        fig_diocotron(res)
