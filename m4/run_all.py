"""run_all.py: Module 4 driver.  Runs every study, caches raw data in data/,
writes figures (light theme in this folder, dark theme in dark/),
results.json and phase_space_for_web.json.

Usage
-----
    python run_all.py               # run everything that is not cached yet
    python run_all.py --only landau # one study: validation, phase, landau,
                                    # nonlinear, warm, noise, figures
    python run_all.py --force       # ignore cached data and rerun
    python run_all.py --quick       # 8x fewer particles (smoke test)
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

import pic1d
from pic1d import (PIC1D, load_two_stream, load_maxwellian, fit_growth,
                   fit_damped_energy, energy_peaks)
from dispersion import (K_MAX_COLD, GAMMA_MAX_COLD, cold_two_stream_gamma,
                        warm_two_stream_gamma, landau_root, penrose_threshold,
                        threshold_vt_at_k, warm_two_stream_complex_root)

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
DARK = os.path.join(HERE, "dark")
RESULTS = os.path.join(HERE, "results.json")
os.makedirs(DATA, exist_ok=True)
os.makedirs(DARK, exist_ok=True)

QUICK = 1  # particle-count divisor, set by --quick


def npart(n):
    return max(2 ** 12, n // QUICK)


# ---------------------------------------------------------------------------
# results.json helpers
# ---------------------------------------------------------------------------
def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    return o


def save_result(key, value):
    """Write one study's numbers to data/result_<key>.json, then rebuild
    results.json from all parts (safe when studies run in parallel)."""
    part = os.path.join(DATA, f"result_{key}.json")
    with open(part, "w") as f:
        json.dump(_clean(value), f, indent=1)
    res = {}
    for fn in sorted(os.listdir(DATA)):
        if fn.startswith("result_") and fn.endswith(".json"):
            with open(os.path.join(DATA, fn)) as f:
                res[fn[7:-5]] = json.load(f)
    res["meta"] = dict(
        generated=time.strftime("%Y-%m-%d %H:%M:%S"),
        python=platform.python_version(), numpy=np.__version__,
        backend=pic1d._BACKEND, quick_divisor=QUICK,
        units=("omega_p = 1 (total electron plasma frequency), eps0 = 1, "
               "electron q/m = -1; lengths in lambda_D for Maxwellian runs "
               "(vth = 1) and in v0/omega_p for beam runs (v0 = 1)"))
    tmp = RESULTS + f".tmp{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(res, f, indent=1)
    os.replace(tmp, RESULTS)


def load_results():
    with open(RESULTS) as f:
        return json.load(f)


def cached(name):
    return os.path.join(DATA, name + ".npz")


# ---------------------------------------------------------------------------
# VALIDATION A: cold two-stream growth rate
# ---------------------------------------------------------------------------
def study_validation(force=False):
    fn = cached("validation")
    if os.path.exists(fn) and not force:
        return
    print("[validation] cold two-stream")
    k = K_MAX_COLD
    L = 2 * np.pi / k
    N, Nx, dt, seed, T = npart(2 ** 18), 64, 0.05, 1e-8, 65.0
    out, store = {}, {}
    for tag, sc, dtt in (("main", 0, dt), ("shapecorr", 2, dt),
                         ("shapecorr_dt0.1", 2, 0.1)):
        x, v = load_two_stream(N, L, 1.0, 0.0, quiet=True,
                               seed_modes=[(1, seed, 0.0)])
        sim = PIC1D(L, Nx, x, v, dtt, shape_correction=sc)
        t0 = time.time()
        d = sim.run(T, modes=(1, 2, 3))
        g, win, ef, se = fit_growth(d["t"], d["Ek"][:, 0])
        Et = d["WE"] + d["KE"]
        lin = d["t"] <= win[1]
        out[tag] = dict(shape_correction=sc, dt=dtt, gamma=g,
                        rel_err_pct=100 * (g / GAMMA_MAX_COLD - 1),
                        fit_window=win, efolds=ef, slope_stderr=se,
                        energy_drift_linear_phase=float(
                            np.max(np.abs(Et[lin] - Et[0])) / Et[0]),
                        energy_drift_full_run=float(
                            np.max(np.abs(Et - Et[0])) / Et[0]),
                        momentum_max=float(np.max(np.abs(d["P"]))),
                        runtime_s=time.time() - t0)
        print("   ", tag, f"gamma={g:.6f} err={out[tag]['rel_err_pct']:+.3f}%")
        if tag == "main":
            store.update(t=d["t"], E1=d["Ek"][:, 0], E2=d["Ek"][:, 1],
                         WE=d["WE"], KE=d["KE"])
    # growth rate vs k (shape-corrected, dt = 0.05).  Seed 1e-6 here: at
    # small k the box also holds faster-growing harmonics (2k, 3k, ...) that
    # start from round-off, and the larger seed lets mode 1 finish its
    # linear phase long before they matter.
    ks = np.array([0.2, 0.3, 0.4, 0.5, K_MAX_COLD, 0.7, 0.8, 0.9])
    gk = []
    seed_k = 1e-6
    for kk in ks:
        Lk = 2 * np.pi / kk
        gth = float(cold_two_stream_gamma(kk))
        Tk = 14.0 / gth + 12.0
        x, v = load_two_stream(npart(2 ** 17), Lk, 1.0, 0.0, quiet=True,
                               seed_modes=[(1, seed_k, 0.0)])
        sim = PIC1D(Lk, 64, x, v, 0.05, shape_correction=2)
        d = sim.run(Tk, modes=(1,))
        g, win, ef, se = fit_growth(d["t"], d["Ek"][:, 0])
        gk.append(dict(k=kk, seed=seed_k, gamma_sim=g, gamma_theory=gth,
                       rel_err_pct=100 * (g / gth - 1), efolds=ef,
                       fit_window=win))
        print(f"    k={kk:.3f} gamma={g:.5f} theory={gth:.5f}")
    out["gamma_vs_k"] = gk
    out["config"] = dict(N=N, Nx=Nx, L=L, k=k, seed_amplitude=seed, T=T,
                         loading="quiet (ordered, interleaved beams)",
                         gamma_theory=GAMMA_MAX_COLD,
                         convention=("two cold beams at +-v0, each with half "
                                     "the electrons; omega_p is the total "
                                     "plasma frequency so each beam has "
                                     "omega_b^2 = omega_p^2/2; gamma_max = "
                                     "omega_p/(2 sqrt 2) at k v0 = "
                                     "sqrt(3/8) omega_p; gamma measured "
                                     "from |E_k1|, i.e. field energy grows "
                                     "at 2 gamma"))
    save_result("validation_cold_two_stream", out)
    np.savez_compressed(fn, **store)


# ---------------------------------------------------------------------------
# Two-stream phase-space movie run (two wavelengths: vortex formation, merger)
# ---------------------------------------------------------------------------
PHASE_FRAMES = np.round(np.arange(40) * 1.5, 6)


def study_phase(force=False):
    fn = cached("phase")
    if os.path.exists(fn) and not force:
        return
    print("[phase] two-stream phase-space run")
    k2 = K_MAX_COLD
    L = 2 * (2 * np.pi / k2)
    N, Nx, dt = npart(2 ** 18), 128, 0.05
    seeds = [(2, 1e-3, 0.0), (1, 1e-4, 0.0)]
    x, v = load_two_stream(N, L, 1.0, 0.0, quiet=True, seed_modes=seeds)
    sim = PIC1D(L, Nx, x, v, dt)
    d = sim.run(PHASE_FRAMES[-1] + 1e-9, modes=(1, 2, 3, 4),
                snap_times=PHASE_FRAMES, snap_n=20000, snap_seed=4)
    ts = np.array([s[0] for s in d["snaps"]])
    xs = np.array([s[1] for s in d["snaps"]])
    vs = np.array([s[2] for s in d["snaps"]])
    np.savez_compressed(fn, ts=ts, xs=xs, vs=vs, t=d["t"], Ek=d["Ek"],
                        WE=d["WE"], KE=d["KE"], L=L)
    save_result("phase_space_run", dict(
        N=N, Nx=Nx, L=L, dt=dt, seeds="mode 2 (k v0 = 0.612): 1e-3, "
        "mode 1 (k v0 = 0.306): 1e-4", frame_times=ts,
        gamma_theory_mode2=float(cold_two_stream_gamma(k2)),
        gamma_theory_mode1=float(cold_two_stream_gamma(k2 / 2))))
    # compact JSON for the web animation: 2000 particles, 3 decimals
    rng = np.random.default_rng(7)
    sel = np.sort(rng.choice(xs.shape[1], 2000, replace=False))
    beam = (np.round(vs[0, sel]) > 0).astype(int)  # beam label from t = 0
    web = dict(
        description=("1D electrostatic PIC, cold symmetric two-stream "
                     "instability, two unstable wavelengths in the box. "
                     "Units: x in v0/omega_p, v in v0, t in 1/omega_p."),
        L=round(L, 4), vmin=-2.5, vmax=2.5, n_particles=2000,
        n_frames=len(ts), beam=beam.tolist(),
        t=[round(float(tt), 3) for tt in ts],
        x=[[round(float(a), 3) for a in xs[i, sel]] for i in range(len(ts))],
        v=[[round(float(a), 3) for a in vs[i, sel]] for i in range(len(ts))])
    with open(os.path.join(HERE, "phase_space_for_web.json"), "w") as f:
        json.dump(web, f, separators=(",", ":"))
    print("    web json bytes:",
          os.path.getsize(os.path.join(HERE, "phase_space_for_web.json")))


# ---------------------------------------------------------------------------
# STUDY 1: Landau damping (linear)
# ---------------------------------------------------------------------------
# k lambda_D: (alpha, run time, fit start, fit end)
LANDAU_CFG = {0.3: (5e-4, 45.0, 5.0, 40.0),
              0.4: (3e-3, 36.0, 4.0, 30.0),
              0.5: (1e-2, 26.0, 4.0, 20.0),
              0.6: (2e-2, 20.0, 4.0, 14.0)}


def study_landau(force=False):
    fn = cached("landau")
    if os.path.exists(fn) and not force:
        return
    print("[landau] linear Landau damping")
    N, Nx, dt = npart(2 ** 21), 64, 0.05
    store, rows = {}, []
    for k, (alpha, T, t0, t1) in LANDAU_CFG.items():
        L = 2 * np.pi / k
        x, v = load_maxwellian(N, L, 1.0, quiet=True, modes=[(1, alpha, 0.0)])
        sim = PIC1D(L, Nx, x, v, dt)
        tic = time.time()
        d = sim.run(T, modes=(1,))
        W1 = 0.25 * L * np.abs(d["Ek"][:, 0]) ** 2  # mode-1 field energy
        fit = fit_damped_energy(d["t"], W1, t0, t1)
        fit_tot = fit_damped_energy(d["t"], d["WE"], t0, t1)
        # window sensitivity: shift start by +2 and end by -5 (all combos)
        gs, ws = [], []
        for a in (t0, t0 + 2.0):
            for b in (t1 - 5.0, t1):
                f2 = fit_damped_energy(d["t"], W1, a, b)
                gs.append(f2["gamma"])
                ws.append(f2["omega"])
        wth = landau_root(k)
        row = dict(k=k, alpha=alpha, N=N, Nx=Nx, dt=dt, L=L,
                   fit_window=(t0, t1),
                   omega_theory=wth.real, gamma_theory=wth.imag,
                   omega_sim=fit["omega"], gamma_sim=fit["gamma"],
                   omega_err_pct=100 * (fit["omega"] / wth.real - 1),
                   gamma_err_pct=100 * (fit["gamma"] / wth.imag - 1),
                   gamma_fit_stderr=fit["gamma_err"],
                   omega_fit_stderr=fit["omega_err"],
                   gamma_window_spread=0.5 * (max(gs) - min(gs)),
                   omega_window_spread=0.5 * (max(ws) - min(ws)),
                   gamma_peak_method=fit["gamma_peak"],
                   omega_peak_method=fit["omega_peak"],
                   gamma_total_WE_fit=fit_tot["gamma"],
                   omega_total_WE_fit=fit_tot["omega"],
                   bounce_freq_initial=float(np.sqrt(k * np.abs(d["Ek"][0, 0]))),
                   rms_rel_resid=fit["rms_rel_resid"],
                   runtime_s=time.time() - tic)
        rows.append(row)
        print(f"    k={k}: wr={fit['omega']:.5f} ({row['omega_err_pct']:+.2f}%)"
              f" g={fit['gamma']:.5f} ({row['gamma_err_pct']:+.2f}%)"
              f" theory {wth:.5f}")
        key = f"k{k}"
        store[key + "_t"] = d["t"]
        store[key + "_W1"] = W1
        store[key + "_WE"] = d["WE"]
        store[key + "_fit"] = np.array([fit["lnA"], fit["gamma"],
                                        fit["omega"], fit["phase"], t0, t1])
    save_result("landau_linear", dict(
        rows=rows, method=("quiet start (ordered x, bit-reversed inverse-CDF "
                           "v), density 1 + alpha cos(kx) by exact "
                           "inverse-CDF displacement; fit of the mode-1 "
                           "field energy W1 = (L/4)|E_k|^2 to "
                           "A exp(2 gamma t) cos^2(omega t + phi)")))
    np.savez_compressed(fn, **store)


# ---------------------------------------------------------------------------
# STUDY 1b: nonlinear Landau damping (trapping)
# ---------------------------------------------------------------------------
def study_nonlinear(force=False):
    fn = cached("nonlinear")
    if os.path.exists(fn) and not force:
        return
    print("[nonlinear] large-amplitude Landau damping")
    k = 0.5
    L = 2 * np.pi / k
    N, Nx, dt, T = npart(2 ** 20), 128, 0.05, 80.0
    store, out = {}, {}
    htimes = (0.0, 5.0, 15.0, 25.0, 40.0, 80.0)
    for alpha in (0.1, 0.5):
        x, v = load_maxwellian(N, L, 1.0, quiet=True, modes=[(1, alpha, 0.0)])
        sim = PIC1D(L, Nx, x, v, dt)
        d = sim.run(T, modes=(1, 2, 3),
                    hist_times=htimes if alpha == 0.5 else (),
                    hist_bins=(128, 160), hist_vrange=(-5, 5))
        key = f"a{alpha}"
        W1 = 0.25 * L * np.abs(d["Ek"][:, 0]) ** 2
        store[key + "_t"] = d["t"]
        store[key + "_WE"] = d["WE"]
        store[key + "_W1"] = W1
        Et = d["WE"] + d["KE"]
        pk = energy_peaks(d["t"], d["WE"])
        tp, Wp = d["t"][pk], d["WE"][pk]
        res = dict(alpha=alpha, N=N, Nx=Nx, dt=dt, T=T,
                   energy_drift=float(np.max(np.abs(Et - Et[0])) / Et[0]),
                   E1_initial=float(np.abs(d["Ek"][0, 0])),
                   bounce_freq_initial=float(np.sqrt(k * np.abs(d["Ek"][0, 0]))),
                   bounce_period_initial=float(
                       2 * np.pi / np.sqrt(k * np.abs(d["Ek"][0, 0]))))
        # envelope minimum (end of the first damping phase)
        early = tp < 40
        jmin = int(np.argmin(np.where(early, Wp, np.inf)))
        res["first_envelope_min_t"] = float(tp[jmin])
        res["first_envelope_min_W_over_W0"] = float(Wp[jmin] / d["WE"][0])
        # initial damping rate from peaks before the minimum
        m1 = (tp > 1.0) & (tp < tp[jmin] - 1e-9)
        if m1.sum() >= 3:
            res["gamma_initial_damping"] = 0.5 * np.polyfit(
                tp[m1], np.log(Wp[m1]), 1)[0]
            res["gamma_initial_window"] = (float(tp[m1][0]), float(tp[m1][-1]))
        # regrowth: peaks from the minimum to the next envelope maximum
        after = np.arange(jmin, len(tp))
        jmax = after[np.argmax(Wp[after][: max(3, np.searchsorted(
            tp[after], tp[jmin] + 30.0))])]
        res["next_envelope_max_t"] = float(tp[jmax])
        res["envelope_min_to_max_dt"] = float(tp[jmax] - tp[jmin])
        m2 = (tp >= tp[jmin]) & (tp <= tp[jmax])
        if m2.sum() >= 3:
            res["gamma_regrowth"] = 0.5 * np.polyfit(
                tp[m2], np.log(Wp[m2]), 1)[0]
        res["peak_times"] = tp
        res["peak_WE"] = Wp
        out[key] = res
        if d["hists"]:
            store[key + "_H"] = np.array([h[1] for h in d["hists"]])
            store[key + "_Ht"] = np.array([h[0] for h in d["hists"]])
            store[key + "_xe"] = d["hists"][0][2]
            store[key + "_ve"] = d["hists"][0][3]
        print(f"    alpha={alpha}: min at t={res['first_envelope_min_t']:.2f},"
              f" gamma0={res.get('gamma_initial_damping')},"
              f" regrowth={res.get('gamma_regrowth')}")
    out["k"] = k
    out["phase_velocity_linear"] = landau_root(k).real / k
    save_result("landau_nonlinear", out)
    np.savez_compressed(fn, **store)


# ---------------------------------------------------------------------------
# STUDY 2: warm two-stream
# ---------------------------------------------------------------------------
WARM_VT = [0.0, 0.1, 0.2, 0.3, 0.4, 0.45, 0.5, 0.55, 0.6, 0.62, 0.66, 0.7]


def study_warm(force=False):
    fn = cached("warm")
    if os.path.exists(fn) and not force:
        return
    print("[warm] warm two-stream sweep")
    k = K_MAX_COLD
    L = 2 * np.pi / k
    Nx, dt, seed = 64, 0.1, 1e-5
    rows, store = [], {}
    for vt in WARM_VT:
        gth = warm_two_stream_gamma(k, 1.0, vt)
        T = 200.0 if gth <= 0 else min(420.0, 16.0 / gth + 40.0)
        # more particles near threshold, where quiet-start noise competes
        # with a slowly growing mode
        N = npart(2 ** 20) if 0.55 <= vt <= 0.62 else npart(2 ** 19)
        x, v = load_two_stream(N, L, 1.0, vt, quiet=True,
                               seed_modes=[(1, seed, 0.0)])
        sim = PIC1D(L, Nx, x, v, dt)
        tic = time.time()
        d = sim.run(T, modes=(1,))
        a = np.abs(d["Ek"][:, 0])
        g, win, ef, se = fit_growth(d["t"], a, lo_factor=10.0, hi_frac=0.1,
                                    t_early=10.0, lo_sat_frac=0.001)
        growth_factor = float(a.max() / a[d["t"] <= 10.0].max())
        grows = growth_factor > 300.0
        row = dict(vt_over_v0=vt, N=N, gamma_theory=gth,
                   gamma_sim=g if grows else None,
                   rel_err_pct=(100 * (g / gth - 1)
                                if grows and gth > 0 else None),
                   fit_window=win if grows else None,
                   efolds=ef if grows else 0.0, slope_stderr=se,
                   amplitude_growth_factor=growth_factor,
                   unstable_in_sim=bool(grows), T=T,
                   runtime_s=time.time() - tic)
        rows.append(row)
        store[f"vt{vt}_t"] = d["t"][::5]
        store[f"vt{vt}_a"] = a[::5]
        print(f"    vt={vt}: sim={g if grows else 'no growth'} theory={gth:.5f}"
              f" growth factor={growth_factor:.3g}")
    vts = np.linspace(0.0, 0.8, 161)
    gk = [warm_two_stream_gamma(k, 1.0, vv) for vv in vts]
    kk = np.linspace(0.02, 1.2, 296)
    gmax = [max(warm_two_stream_gamma(q, 1.0, vv) for q in kk) for vv in vts]
    # confirm the growing root is purely growing (omega_r = 0)
    checks = []
    for vt in (0.2, 0.4, 0.6):
        g = warm_two_stream_gamma(k, 1.0, vt)
        r = warm_two_stream_complex_root(k, 1.0, vt, 0.05 + 1j * g)
        checks.append(dict(vt=vt, root_real=r.real, root_imag=r.imag))
    save_result("warm_two_stream", dict(
        rows=rows, k=k, Nx=Nx, dt=dt, seed_amplitude=seed,
        growth_criterion="max|E_k1| / max|E_k1|(t<=10) > 300",
        threshold_vt_at_this_k=threshold_vt_at_k(k),
        penrose_threshold_vt_over_v0=1.0 / penrose_threshold(),
        purely_growing_root_check=checks))
    np.savez_compressed(fn, vts=vts, gk=gk, gmax=gmax, **store)


# ---------------------------------------------------------------------------
# STUDY 3: quiet start vs random loading
# ---------------------------------------------------------------------------
def thermal_noise_estimate(N, L, Nx, initial=False):
    """Field energy expected from N finite-size (CIC) thermal macroparticles.

    Equilibrium: W = (T/2) sum_m S^2/(k^2 + S^2) (Debye-shielded), with
    T = L/N the macroparticle temperature in these units.  Initial random
    load (not yet shielded): W = (T/2) sum_m S^2/k^2.  Aliasing ignored.
    """
    dx = L / Nx
    m = np.arange(1, Nx // 2)
    k = 2 * np.pi * m / L
    S = np.sinc(k * dx / (2 * np.pi)) ** 2
    terms = S ** 2 / k ** 2 if initial else S ** 2 / (k ** 2 + S ** 2)
    return (L / N) / 2 * 2 * np.sum(terms)   # factor 2: +k and -k


def study_noise(force=False):
    fn = cached("noise")
    if os.path.exists(fn) and not force:
        return
    print("[noise] quiet start vs random loading")
    L, Nx, dt, T = 2 * np.pi / 0.3, 64, 0.1, 60.0
    Ns = [2 ** p for p in (12, 14, 16, 18, 20)]
    rows, store = [], {}
    for N in Ns:
        for kind in ("random", "quiet"):
            nseeds = 3 if (kind == "random" and N <= 2 ** 16) else 1
            vals, vals0 = [], []
            for s in range(nseeds):
                rng = np.random.default_rng(100 + s)
                x, v = load_maxwellian(N, L, 1.0, quiet=(kind == "quiet"),
                                       rng=rng)
                sim = PIC1D(L, Nx, x, v, dt)
                d = sim.run(T, modes=(1,))
                m = d["t"] >= 10.0
                vals.append(np.mean(d["WE"][m]))
                vals0.append(d["WE"][0])
                if s == 0 and N == 2 ** 16:
                    store[f"{kind}_t"] = d["t"]
                    store[f"{kind}_WE"] = d["WE"]
            rows.append(dict(N=N, loading=kind, seeds=nseeds,
                             WE_mean_t10_60=float(np.mean(vals)),
                             WE_mean_t10_60_sd=float(np.std(vals)),
                             WE_initial=float(np.mean(vals0)),
                             KE_total=float(d["KE"][0]),
                             theory_equilibrium=thermal_noise_estimate(N, L, Nx),
                             theory_initial_random=thermal_noise_estimate(
                                 N, L, Nx, initial=True)))
            print(f"    N={N} {kind}: <WE>={np.mean(vals):.3e} "
                  f"WE(0)={np.mean(vals0):.3e} est={rows[-1]['theory_equilibrium']:.3e}")
    fits = {}
    for kind in ("random", "quiet"):
        nn = np.array([r["N"] for r in rows if r["loading"] == kind])
        ww = np.array([r["WE_mean_t10_60"] for r in rows if r["loading"] == kind])
        fits[kind] = float(np.polyfit(np.log(nn), np.log(ww), 1)[0])
    # two-stream linear phase: random vs quiet, same seed
    k = K_MAX_COLD
    Lk = 2 * np.pi / k
    ts_rows = []
    for kind, N in (("random", 2 ** 16), ("random", 2 ** 20), ("quiet", 2 ** 16)):
        rng = np.random.default_rng(5)
        x, v = load_two_stream(N, Lk, 1.0, 0.0, quiet=(kind == "quiet"),
                               rng=rng, seed_modes=[(1, 1e-6, 0.0)])
        sim = PIC1D(Lk, 64, x, v, 0.05)
        d = sim.run(60.0, modes=(1,))
        a = np.abs(d["Ek"][:, 0])
        g, win, ef, se = fit_growth(d["t"], a, lo_factor=5.0, hi_frac=0.05,
                                    t_early=2.0)
        a0 = float(a[d["t"] <= 2.0].max())
        ts_rows.append(dict(loading=kind, N=N, start_level=a0,
                            saturation_amplitude=float(a.max()),
                            t_saturation=float(d["t"][np.argmax(a)]),
                            gamma=g, rel_err_pct=100 * (g / GAMMA_MAX_COLD - 1)
                            if np.isfinite(g) else None,
                            fit_window=win, efolds=ef,
                            decades_resolved=float(np.log10(a.max() / a0))))
        store[f"ts_{kind}_{N}_t"] = d["t"]
        store[f"ts_{kind}_{N}_a"] = a
        print(f"    two-stream {kind} N={N}: gamma={g} efolds={ef:.1f}")
    save_result("noise", dict(thermal=rows, loglog_slope=fits,
                              L=L, Nx=Nx, dt=dt, average_window=(10.0, T),
                              two_stream=ts_rows))
    np.savez_compressed(fn, **store)


# ---------------------------------------------------------------------------
# Figures (light and dark)
# ---------------------------------------------------------------------------
THEMES = {
    "light": dict(bg="#ffffff", ink="#191919", ink2="#666666", grid="#e7e7e7",
                  axis="#c2c2c2", c1="#257de0", c2="#f47230", c3="#00b894",
                  c4="#6a4ce2", seq=["#ffffff", "#cce3fd", "#6aabf1",
                                     "#2370cd", "#0e3d7e"]),
    "dark": dict(bg="#191919", ink="#efefef", ink2="#9c9c9c", grid="#303030",
                 axis="#474747", c1="#338ced", c2="#e76624", c3="#00a888",
                 c4="#9887ef", seq=["#191919", "#0f4a96", "#257de0",
                                    "#6aabf1", "#cce3fd"]),
}


def set_theme(name):
    th = THEMES[name]
    plt.rcParams.update({
        "figure.facecolor": th["bg"], "axes.facecolor": th["bg"],
        "savefig.facecolor": th["bg"], "text.color": th["ink"],
        "axes.labelcolor": th["ink"], "axes.edgecolor": th["axis"],
        "xtick.color": th["ink2"], "ytick.color": th["ink2"],
        "axes.titlecolor": th["ink"], "grid.color": th["grid"],
        "axes.grid": True, "grid.linewidth": 0.6, "font.size": 10,
        "axes.titlesize": 11, "legend.frameon": False,
        "legend.labelcolor": th["ink"], "lines.linewidth": 1.6,
        "axes.spines.top": False, "axes.spines.right": False,
        "font.family": "DejaVu Sans"})
    return th


def savefig(fig, name, theme):
    path = os.path.join(HERE if theme == "light" else DARK, name)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def fig_validation(theme):
    th = set_theme(theme)
    r = load_results()["validation_cold_two_stream"]
    d = np.load(cached("validation"))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    t, a = d["t"], np.abs(d["E1"])
    ax[0].semilogy(t, a, color=th["c1"], label="PIC, mode k1 (|E_k1|)")
    ax[0].semilogy(t, np.abs(d["E2"]) + 1e-18, color=th["c3"], lw=1.0,
                   label="PIC, mode 2k1 (stable)")
    m = r["main"]
    t0, t1 = m["fit_window"]
    sel = (t >= t0) & (t <= t1)
    p = np.polyfit(t[sel], np.log(a[sel]), 1)
    ax[0].semilogy(t[sel], np.exp(np.polyval(p, t[sel])), "--",
                   color=th["c2"], lw=2,
                   label=f"fit: gamma = {m['gamma']:.5f}")
    tt = np.array([t0, t1])
    ax[0].semilogy(tt, np.exp(np.polyval(p, t0)) * np.exp(
        GAMMA_MAX_COLD * (tt - t0)) * 3, ":", color=th["ink2"],
        label="theory slope 0.35355 (offset x3)")
    ax[0].axvspan(t0, t1, color=th["c1"], alpha=0.07, lw=0)
    ax[0].set_ylim(1e-14, 2)
    ax[0].set_xlabel("time  t  [1/omega_p]")
    ax[0].set_ylabel("mode amplitude  |E_k|")
    ax[0].set_title(f"(a) Cold two-stream at k v0 = sqrt(3/8) omega_p: "
                    f"error {m['rel_err_pct']:+.3f}%", loc="left")
    ax[0].legend(loc="lower right", fontsize=8.5)
    kk = np.linspace(0.001, 1.05, 400)
    ax[1].plot(kk, cold_two_stream_gamma(kk), color=th["c2"],
               label="cold-beam dispersion relation")
    gk = r["gamma_vs_k"]
    ax[1].plot([g["k"] for g in gk], [g["gamma_sim"] for g in gk], "o",
               ms=8, mfc=th["c1"], mec=th["bg"], mew=1.5,
               label="PIC (shape-corrected, N = 2^17)")
    ax[1].axhline(GAMMA_MAX_COLD, color=th["ink2"], lw=0.8, ls=":")
    ax[1].text(0.02, GAMMA_MAX_COLD + 0.008, "omega_p/(2 sqrt 2) = 0.3536",
               color=th["ink2"], fontsize=8.5)
    ax[1].set_xlabel("wavenumber  k v0 / omega_p")
    ax[1].set_ylabel("growth rate  gamma / omega_p")
    worst = max(abs(g["rel_err_pct"]) for g in gk)
    ax[1].set_title(f"(b) Growth rate vs k (worst error {worst:.2f}%)",
                    loc="left")
    ax[1].set_ylim(0, 0.42)
    ax[1].legend(loc="lower center", fontsize=8.5)
    fig.tight_layout()
    savefig(fig, "two_stream_validation.png", theme)


def fig_phase(theme):
    th = set_theme(theme)
    d = np.load(cached("phase"))
    ts, xs, vs, L = d["ts"], d["xs"], d["vs"], float(d["L"])
    want = [0.0, 13.5, 18.0, 21.0, 24.0, 30.0, 39.0, 58.5]
    fig, axs = plt.subplots(2, 4, figsize=(13, 6), sharex=True, sharey=True)
    beam = vs[0] > 0
    for ax, tw in zip(axs.flat, want):
        i = int(np.argmin(np.abs(ts - tw)))
        ax.scatter(xs[i, beam], vs[i, beam], s=0.4, color=th["c1"],
                   rasterized=True, lw=0)
        ax.scatter(xs[i, ~beam], vs[i, ~beam], s=0.4, color=th["c2"],
                   rasterized=True, lw=0)
        ax.set_title(f"t = {ts[i]:.1f} / omega_p", loc="left", fontsize=10)
        ax.set_xlim(0, L)
        ax.set_ylim(-2.6, 2.6)
        ax.grid(False)
    for ax in axs[1]:
        ax.set_xlabel("position  x  [v0/omega_p]")
    for ax in axs[:, 0]:
        ax.set_ylabel("velocity  v / v0")
    axs[0, 0].text(0.03, 0.9, "beam +v0", color=th["c1"],
                   transform=axs[0, 0].transAxes, fontsize=9)
    axs[0, 0].text(0.03, 0.04, "beam -v0", color=th["c2"],
                   transform=axs[0, 0].transAxes, fontsize=9)
    fig.suptitle("Two-stream instability in phase space: the beams bunch, "
                 "then roll up into two electron vortices (one per fastest-"
                 "growing wavelength) that start to interact",
                 x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    savefig(fig, "two_stream_phase_space.png", theme)


def fig_landau(theme):
    th = set_theme(theme)
    r = load_results()["landau_linear"]["rows"]
    d = np.load(cached("landau"))
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5))
    for ax, row in zip(axs.flat, r):
        key = f"k{row['k']}"
        t, W1 = d[key + "_t"], d[key + "_W1"]
        lnA, g, w, ph, t0, t1 = d[key + "_fit"]
        ax.semilogy(t, W1, color=th["c1"], lw=1.1, label="PIC mode-1 field energy")
        tt = np.linspace(t0, t1, 1500)
        ax.semilogy(tt, np.exp(lnA + 2 * g * tt), "--", color=th["c2"], lw=1.8,
                    label=f"fit envelope, gamma = {g:.4f}")
        gth = row["gamma_theory"]
        ax.semilogy(tt, np.exp(lnA + 2 * gth * tt) * 2.5, ":", color=th["ink2"],
                    lw=1.4, label=f"theory slope, gamma = {gth:.4f} (x2.5)")
        ax.axvspan(t0, t1, color=th["c1"], alpha=0.07, lw=0)
        ax.set_ylim(W1[t <= t1].max() * 1e-5, W1.max() * 8)
        ax.set_title(f"k lambda_D = {row['k']}, alpha = {row['alpha']:g}:  "
                     f"gamma err {row['gamma_err_pct']:+.1f}%, "
                     f"omega_r err {row['omega_err_pct']:+.2f}%",
                     loc="left", fontsize=10)
        ax.set_xlabel("time  t  [1/omega_p]")
        ax.set_ylabel("W1 = (L/4)|E_k|^2")
        ax.legend(loc="lower left", fontsize=8)
    fig.suptitle("Linear Landau damping: PIC field energy vs exact kinetic "
                 "roots (shaded = fit window)", x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    savefig(fig, "landau_damping.png", theme)


def fig_landau_table(theme):
    th = set_theme(theme)
    r = load_results()["landau_linear"]["rows"]
    cols = ["k lambda_D", "alpha", "omega_r theory", "omega_r PIC", "err %",
            "gamma theory", "gamma PIC", "err %", "fit +- window"]
    cells = []
    for row in r:
        cells.append([f"{row['k']:.1f}", f"{row['alpha']:g}",
                      f"{row['omega_theory']:.4f}", f"{row['omega_sim']:.4f}",
                      f"{row['omega_err_pct']:+.2f}",
                      f"{row['gamma_theory']:.4f}", f"{row['gamma_sim']:.4f}",
                      f"{row['gamma_err_pct']:+.1f}",
                      f"+-{row['gamma_window_spread']:.4f}"])
    fig, ax = plt.subplots(figsize=(10, 2.0))
    ax.axis("off")
    tb = ax.table(cellText=cells, colLabels=cols, loc="center",
                  cellLoc="center")
    tb.auto_set_font_size(False)
    tb.set_fontsize(9.5)
    tb.scale(1, 1.5)
    for (i, j), c in tb.get_celld().items():
        c.set_edgecolor(th["grid"])
        c.set_facecolor(th["bg"])
        c.get_text().set_color(th["ink"] if i > 0 else th["ink2"])
        if i == 0:
            c.get_text().set_fontweight("bold")
    ax.set_title("Landau damping: PIC vs roots of 1 + [1 + zeta Z(zeta)]/(k lambda_D)^2 = 0",
                 loc="left", fontsize=11)
    savefig(fig, "landau_table.png", theme)


def fig_nonlinear(theme):
    th = set_theme(theme)
    res = load_results()["landau_nonlinear"]
    d = np.load(cached("nonlinear"))
    dl = np.load(cached("landau"))
    H, Ht = d["a0.5_H"], d["a0.5_Ht"]
    xe, ve = d["a0.5_xe"], d["a0.5_ve"]
    cmap = LinearSegmentedColormap.from_list("seq", th["seq"])
    fig = plt.figure(figsize=(13, 7.2))
    gs = fig.add_gridspec(2, 4, width_ratios=[1.35, 1, 1, 1])
    ax0 = fig.add_subplot(gs[:, 0])
    t = dl["k0.5_t"]
    ax0.semilogy(t, dl["k0.5_WE"] / dl["k0.5_WE"][0], color=th["c3"],
                 lw=1.0, label="alpha = 0.01 (linear)")
    for alpha, c in ((0.1, th["c1"]), (0.5, th["c2"])):
        tt, W = d[f"a{alpha}_t"], d[f"a{alpha}_WE"]
        ax0.semilogy(tt, W / W[0], color=c, lw=1.0, label=f"alpha = {alpha}")
    gl = landau_root(0.5).imag
    tl = np.linspace(0, 20, 50)
    ax0.semilogy(tl, 0.5 * np.exp(2 * gl * tl), ":", color=th["ink2"],
                 label=f"linear rate 2 gamma = {2 * gl:.3f}")
    a5 = res["a0.5"]
    ax0.axvline(a5["first_envelope_min_t"], color=th["c2"], lw=0.8, ls="--")
    ax0.set_xlabel("time  t  [1/omega_p]")
    ax0.set_ylabel("field energy  W_E(t) / W_E(0)")
    ax0.set_ylim(1e-7, 3)
    ax0.set_xlim(0, 80)
    ax0.set_title("(a) k lambda_D = 0.5: damping stops,\n"
                  "trapped electrons make the field bounce", loc="left")
    ax0.legend(loc="lower left", fontsize=8.5)
    vphi = res["phase_velocity_linear"]
    axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in (1, 2, 3)]
    for ax, h, tt in zip(axes, H, Ht):
        f = h.T / h.max()
        ax.imshow(f, origin="lower", aspect="auto", cmap=cmap,
                  extent=[xe[0], xe[-1], ve[0], ve[-1]], vmin=0, vmax=0.6,
                  interpolation="nearest")
        ax.axhline(vphi, color=th["c2"], lw=0.7, ls="--")
        ax.set_title(f"t = {tt:.0f} / omega_p", loc="left", fontsize=10)
        ax.grid(False)
        ax.set_ylim(-1, 5)
    for ax in axes[3:]:
        ax.set_xlabel("x  [lambda_D]")
    for ax in (axes[0], axes[3]):
        ax.set_ylabel("v / vth")
    axes[0].text(0.03, 0.88, f"dashed: v_phase = {vphi:.2f} vth",
                 transform=axes[0].transAxes, fontsize=8, color=th["ink"])
    fig.suptitle("(b) Nonlinear Landau damping, alpha = 0.5: phase-space "
                 "density f(x, v) shows the trapping vortex at the wave "
                 "phase velocity", x=0.36, ha="left", fontsize=11, y=1.0)
    fig.tight_layout()
    savefig(fig, "landau_nonlinear_phase_space.png", theme)


def fig_warm(theme):
    th = set_theme(theme)
    res = load_results()["warm_two_stream"]
    d = np.load(cached("warm"))
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
    ax[0].plot(d["vts"], d["gk"], color=th["c2"],
               label="kinetic theory at the box mode k v0 = 0.612")
    ax[0].plot(d["vts"], d["gmax"], "--", color=th["ink2"], lw=1.2,
               label="kinetic theory, fastest k (any wavelength)")
    rows = res["rows"]
    xs = [r_["vt_over_v0"] for r_ in rows if r_["unstable_in_sim"]]
    ys = [r_["gamma_sim"] for r_ in rows if r_["unstable_in_sim"]]
    ax[0].plot(xs, ys, "o", ms=8, mfc=th["c1"], mec=th["bg"], mew=1.5,
               label="PIC (fit of |E_k1| growth)")
    xn = [r_["vt_over_v0"] for r_ in rows if not r_["unstable_in_sim"]]
    ax[0].plot(xn, [0] * len(xn), "x", ms=9, mew=2, color=th["c1"],
               label="PIC: no growth")
    thr = res["threshold_vt_at_this_k"]
    pen = res["penrose_threshold_vt_over_v0"]
    ax[0].axvline(thr, color=th["c2"], lw=0.8, ls=":")
    ax[0].axvline(pen, color=th["ink2"], lw=0.8, ls=":")
    ax[0].text(thr - 0.01, 0.36, f"mode stable\nabove {thr:.3f}", ha="right",
               fontsize=8, color=th["ink"])
    ax[0].text(pen + 0.008, 0.36, f"Penrose\n{pen:.3f}", fontsize=8,
               color=th["ink"])
    ax[0].set_xlabel("beam thermal spread  vt / v0")
    ax[0].set_ylabel("growth rate  gamma / omega_p")
    ax[0].set_ylim(-0.01, 0.4)
    ax[0].set_xlim(-0.02, 0.84)
    ax[0].set_title("(a) Warm two-stream: growth falls and shuts off",
                    loc="left")
    ax[0].legend(loc="lower left", fontsize=8)
    for vt, c in ((0.0, th["c1"]), (0.4, th["c3"]), (0.6, th["c2"]),
                  (0.7, th["c4"])):
        ax[1].semilogy(d[f"vt{vt}_t"], d[f"vt{vt}_a"], color=c, lw=1.2,
                       label=f"vt/v0 = {vt}")
    ax[1].set_xlabel("time  t  [1/omega_p]")
    ax[1].set_ylabel("mode amplitude  |E_k1|")
    ax[1].set_title("(b) Mode history for selected spreads", loc="left")
    ax[1].legend(loc="lower right", fontsize=8.5)
    ax[1].set_xlim(0, 250)
    fig.tight_layout()
    savefig(fig, "warm_beam_growth.png", theme)


def fig_noise(theme):
    th = set_theme(theme)
    res = load_results()["noise"]
    d = np.load(cached("noise"))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    rows = res["thermal"]
    for kind, c, mk in (("random", th["c2"], "o"), ("quiet", th["c1"], "s")):
        nn = [r_["N"] for r_ in rows if r_["loading"] == kind]
        ww = [r_["WE_mean_t10_60"] for r_ in rows if r_["loading"] == kind]
        ax[0].loglog(nn, ww, mk + "-", color=c, ms=7, mec=th["bg"],
                     label=f"{kind} loading (slope {res['loglog_slope'][kind]:.2f})")
    nn = np.array([r_["N"] for r_ in rows if r_["loading"] == "random"])
    est = [r_["theory_equilibrium"] for r_ in rows if r_["loading"] == "random"]
    ax[0].loglog(nn, est, ":", color=th["ink2"],
                 label="thermal estimate (T/2) sum S^2/(k^2+S^2)")
    ax[0].set_xlabel("number of particles  N")
    ax[0].set_ylabel("mean field energy, t = 10 to 60")
    ax[0].set_title("(a) Noise floor in a thermal plasma", loc="left")
    ax[0].legend(loc="lower left", fontsize=8)
    for kind, c in (("random", th["c2"]), ("quiet", th["c1"])):
        ax[1].semilogy(d[f"{kind}_t"], d[f"{kind}_WE"] + 1e-30, color=c, lw=1,
                       label=f"{kind}, N = 2^16")
    ax[1].set_xlabel("time  t  [1/omega_p]")
    ax[1].set_ylabel("field energy  W_E")
    ax[1].set_title("(b) Thermal plasma, no perturbation", loc="left")
    ax[1].legend(loc="lower right", fontsize=8.5)
    ax[1].set_ylim(1e-9, None)
    for (kind, N), c in ((("random", 2 ** 16), th["c2"]),
                         (("random", 2 ** 20), th["c4"]),
                         (("quiet", 2 ** 16), th["c1"])):
        ax[2].semilogy(d[f"ts_{kind}_{N}_t"], d[f"ts_{kind}_{N}_a"], color=c,
                       lw=1.2, label=f"{kind}, N = 2^{int(np.log2(N))}")
    tt = np.linspace(0, 60, 10)
    ax[2].set_xlabel("time  t  [1/omega_p]")
    ax[2].set_ylabel("mode amplitude  |E_k1|")
    ax[2].set_title("(c) Cold two-stream, same 1e-6 seed", loc="left")
    ax[2].legend(loc="lower right", fontsize=8.5)
    fig.tight_layout()
    savefig(fig, "quiet_start_noise.png", theme)


FIGS = [("validation", fig_validation), ("phase", fig_phase),
        ("landau", fig_landau), ("landau", fig_landau_table),
        ("nonlinear", fig_nonlinear), ("warm", fig_warm),
        ("noise", fig_noise)]


def make_figures(only=None):
    for name, fn in FIGS:
        if only and name != only:
            continue
        if not os.path.exists(cached(name)):
            continue
        for theme in ("light", "dark"):
            fn(theme)
        print(f"[figures] {fn.__name__} done")


STUDIES = {"validation": study_validation, "phase": study_phase,
           "landau": study_landau, "nonlinear": study_nonlinear,
           "warm": study_warm, "noise": study_noise}


def main():
    global QUICK
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    if a.quick:
        QUICK = 8
    for name, fn in STUDIES.items():
        if a.only and a.only not in (name, "figures"):
            continue
        if a.only != "figures":
            tic = time.time()
            fn(force=a.force)
            print(f"[{name}] {time.time() - tic:.0f} s")
        make_figures(only=None if a.only in (None, "figures") else name)


if __name__ == "__main__":
    main()
