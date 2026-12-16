"""ia_analyze.py: fit the saved ion-acoustic runs, compare with kinetic and
fluid theory, write results_ion_acoustic.json and the figures.

Fit: Re[n_i,k(t)] (ion density Fourier amplitude of mode 1, normalized to
the mean density) to A exp(gamma t) cos(omega t + phi) + c on a window
that starts once the next ion root has decayed by about e^-5 relative to
the least-damped root (start time from theory, no other theory input).
Cross-checks: the same fit on Re[n_e,k] and on Im[E_k]; window spread from
shifting the start later and the end earlier.
"""
import glob
import json
import os
import time
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ia_dispersion import ia_root, fluid_omega, weak_damping_gamma, scan_roots
from ia_pic2species import fit_damped_cos

warnings.filterwarnings("ignore", category=RuntimeWarning)
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

# fit windows [t0, t1] in 1/omega_pe
WINDOWS = {"tau1": (100, 340), "tau3": (150, 790), "tau10": (280, 1390),
           "tau20": (400, 1590), "tau20_lowamp": (400, 1590),
           "tau10_M25": (140, 690), "tau3_N19": (150, 790)}


def second_root(k, tau, M, w1):
    wf = fluid_omega(k, tau, M)
    grid = [a + 1j * b for a in np.linspace(0.2, 3, 12) * wf
            for b in np.linspace(-1.5, -0.01, 10) * wf]
    r = [w for w in scan_roots(k, tau, M, grid)
         if w.real < 0.5 and abs(w - w1) > 1e-6]
    return r[0] if r else None


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


def analyze():
    rows = {}
    for fn in sorted(glob.glob(os.path.join(DATA, "*.npz"))):
        d = np.load(fn)
        meta = json.loads(str(d["meta"]))
        name = meta["name"]
        k, tau, M = meta["k"], meta["tau"], meta["M"]
        t0, t1 = WINDOWS[name]
        t1 = min(t1, d["t"][-1])
        w = ia_root(k, tau, M)
        w2 = second_root(k, tau, M, w)
        wf = fluid_omega(k, tau, M)
        wf_iso = fluid_omega(k, tau, M, gamma_i=1.0)
        t = d["t"]
        fi = fit_damped_cos(t, d["n_i"].real, t0, t1)
        fe = fit_damped_cos(t, d["n_e"].real, t0, t1)
        fE = fit_damped_cos(t, d["E1"].imag, t0, t1)
        gs, ws = [], []
        span = t1 - t0
        for a in (t0, t0 + 0.15 * span):
            for b in (t1 - 0.15 * span, t1):
                f2 = fit_damped_cos(t, d["n_i"].real, a, b)
                gs.append(f2["gamma"])
                ws.append(f2["omega"])
        row = dict(meta)
        row.update(
            omega_kinetic=w.real, gamma_kinetic=w.imag,
            gamma_over_omega_kinetic=w.imag / w.real,
            second_root=(None if w2 is None else [w2.real, w2.imag]),
            omega_fluid_gamma_i_3=wf, omega_fluid_isothermal_ions=wf_iso,
            fluid_vs_kinetic_pct=100 * (wf / w.real - 1),
            gamma_weak_damping_formula=weak_damping_gamma(k, tau, M),
            fit_window=[t0, t1],
            omega_pic=fi["omega"], gamma_pic=fi["gamma"],
            omega_pic_stderr=fi["omega_err"], gamma_pic_stderr=fi["gamma_err"],
            omega_err_pct=100 * (fi["omega"] / w.real - 1),
            gamma_err_pct=100 * (fi["gamma"] / w.imag - 1),
            omega_window_spread=0.5 * (max(ws) - min(ws)),
            gamma_window_spread=0.5 * (max(gs) - min(gs)),
            omega_guess_zero_crossings=fi["omega_guess"],
            gamma_guess_extrema=fi["gamma_guess"],
            fit_offset=fi["offset"], fit_rms_rel_resid=fi["rms_rel_resid"],
            omega_pic_electron_density=fe["omega"],
            gamma_pic_electron_density=fe["gamma"],
            omega_pic_E=fE["omega"], gamma_pic_E=fE["gamma"],
            amplitude_at_t0=float(np.exp(fi["lnA"] + fi["gamma"] * t0)),
            amplitude_at_t1=float(np.exp(fi["lnA"] + fi["gamma"] * t1)),
        )
        rows[name] = row
        print(f"{name:13s} w_th={w.real:.5f} w_pic={fi['omega']:.5f} "
              f"({row['omega_err_pct']:+.2f}%)  g_th={w.imag:.5f} "
              f"g_pic={fi['gamma']:.5f} ({row['gamma_err_pct']:+.1f}%) "
              f"spread g {row['gamma_window_spread']:.1e} "
              f"| e: {fe['omega']:.5f} {fe['gamma']:.5f} "
              f"E: {fE['omega']:.5f} {fE['gamma']:.5f} "
              f"| dE {meta['energy_rel_drift']:.1e} {meta['runtime_s']:.0f}s")
    return rows


def theory_curve(k=0.3, M=100):
    taus = np.geomspace(1, 30, 60)
    ws = []
    w = None
    for tau in taus[::-1]:
        w = ia_root(k, tau, M) if w is None else ia_root(k, tau, M,
                                                          tau_start=tau * 1.06,
                                                          nstep=3)
        ws.append(w)
    ws = np.array(ws[::-1])
    return taus, ws


def figures(rows):
    plt.rcParams.update({"figure.facecolor": "white", "axes.facecolor": "white",
                         "savefig.facecolor": "white", "font.size": 10})
    main = [n for n in ("tau1", "tau3", "tau10", "tau20") if n in rows]
    colors = {"tau1": "#c0392b", "tau3": "#e67e22", "tau10": "#2e86c1",
              "tau20": "#1b4f72"}
    # Figure 1: ion density mode vs time with fitted envelopes
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.4))
    for ax, n in zip(axs.flat, main):
        r = rows[n]
        d = np.load(os.path.join(DATA, n + ".npz"))
        t, y = d["t"], d["n_i"].real / r["alpha"]
        ax.plot(t, y, color=colors[n], lw=1.0, label="PIC ion density mode")
        t0, t1 = r["fit_window"]
        tt = np.linspace(t0, t1, 400)
        A = r["amplitude_at_t0"] / r["alpha"]
        ax.plot(tt, A * np.exp(r["gamma_pic"] * (tt - t0)), "k--", lw=1,
                label="fitted envelope")
        ax.plot(tt, -A * np.exp(r["gamma_pic"] * (tt - t0)), "k--", lw=1)
        ax.plot(tt, A * np.exp(r["gamma_kinetic"] * (tt - t0)), ":",
                color="0.45", lw=1.4, label="kinetic theory envelope")
        ax.axvspan(t0, t1, color="0.93", zorder=0)
        ax.set_title(f"Te/Ti = {r['tau']:g}:  omega {r['omega_pic']:.4f} "
                     f"(theory {r['omega_kinetic']:.4f}),  gamma "
                     f"{r['gamma_pic']:.4f} ({r['gamma_kinetic']:.4f})",
                     fontsize=8.5)
        ax.set_xlabel("t  [1/omega_pe]")
        ax.set_ylabel("n_i,k / alpha")
        ax.axhline(0, color="0.7", lw=0.6)
    axs.flat[0].legend(fontsize=7.5, loc="upper right")
    fig.suptitle("Ion-acoustic wave, k lambda_De = 0.3, mi/me = 100: "
                 "standing wave decay in the PIC (shaded = fit window)",
                 fontsize=10.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "ia_waveforms.png"), dpi=150)
    plt.close(fig)

    # Figure 2: omega and -gamma/omega vs Te/Ti, theory curve + PIC points
    taus, ws = theory_curve()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4))
    a1.plot(taus, ws.real, "k-", lw=1.5, label="kinetic root")
    a1.plot(taus, fluid_omega(0.3, taus, 100), "--", color="0.5",
            label="fluid, cs^2 = (Te + 3Ti)/mi")
    a2.semilogy(taus, -ws.imag / ws.real, "k-", lw=1.5, label="kinetic root")
    a2.semilogy(taus, [-weak_damping_gamma(0.3, tt, 100) /
                       fluid_omega(0.3, tt, 100) for tt in taus], "--",
                color="0.5", label="weak-damping formula")
    for n in main:
        r = rows[n]
        a1.errorbar(r["tau"], r["omega_pic"], fmt="o", color=colors[n], ms=7)
        a2.plot(r["tau"], -r["gamma_pic"] / r["omega_pic"], "o",
                color=colors[n], ms=7)
    a1.plot([], [], "o", color="0.3", label="PIC (mi/me = 100)")
    a2.plot([], [], "o", color="0.3", label="PIC (mi/me = 100)")
    for a in (a1, a2):
        a.set_xscale("log")
        a.set_xlabel("Te / Ti")
        a.legend(fontsize=8)
        a.grid(alpha=0.3, which="both")
    a1.set_ylabel("omega_r  [omega_pe]")
    a2.set_ylabel("damping per radian, -gamma / omega_r")
    a1.set_title("Frequency", fontsize=10)
    a2.set_title("Landau damping", fontsize=10)
    fig.suptitle("Ion-acoustic dispersion at k lambda_De = 0.3: PIC vs "
                 "kinetic theory", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "ia_dispersion_vs_pic.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    rows = analyze()
    theory = {}
    for M in (100, 25):
        for tau in (1, 3, 10, 20):
            w = ia_root(0.3, tau, M)
            theory[f"M{M}_tau{tau}"] = dict(
                M=M, tau=tau, omega=w.real, gamma=w.imag,
                omega_fluid=fluid_omega(0.3, tau, M),
                gamma_weak_formula=weak_damping_gamma(0.3, tau, M))
    out = dict(
        generated=time.strftime("%Y-%m-%d %H:%M:%S"),
        units=("omega_pe = 1, eps0 = 1, electron q/m = -1, Te = 1, lengths "
               "in lambda_De; ions charge +1, mass M = mi/me, Ti = Te/tau"),
        fluid_formula=("omega = k cs / sqrt(1 + k^2 lambda_De^2), cs = "
                       "sqrt((Te + 3 Ti)/mi) (isothermal electrons, 1D "
                       "adiabatic ions); also listed with Ti term gamma_i = 1"),
        kinetic_formula=("1 + sum_s [1 + zeta_s Z(zeta_s)]/(k lambda_Ds)^2 = 0,"
                         " zeta_s = omega/(sqrt2 k vts); least-damped ion "
                         "root by continuation in Te/Ti from 40"),
        runs=rows, theory_table=theory)
    with open(os.path.join(HERE, "results_ion_acoustic.json"), "w") as f:
        json.dump(clean(out), f, indent=1)
    figures(rows)
    print("written results_ion_acoustic.json and figures")
