"""run_all.py: reproduces every figure and number of Module 3.

Usage
    python run_all.py              # everything (about 10 to 15 minutes)
    python run_all.py gyration     # one or more named sections:
                                   # gyration orbits trapped alpha benchmark
Outputs (next to this file): PNG figures, results.json, orbits_for_web.json.
Sections merge their numbers into results.json, so they can run separately.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from mpl_toolkits.mplot3d import Axes3D  # noqa: E402,F401

import orbits as ob  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results.json")

# ------------------------------------------------------------------ devices
# Representative values, not a reconstruction of any real discharge.
MEDIUM = ob.Tokamak(R0=1.7, a=0.5, B0=2.0, q0=1.0, qa=4.0,
                    name="medium tokamak (DIII-D / ASDEX Upgrade class, representative)")
ITER = ob.Tokamak(R0=6.2, a=2.0, B0=5.3, q0=1.0, qa=3.0,
                  name="ITER-like (circular, representative)")

# ------------------------------------------------------------------ style
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
C1, C2, C3, C4, C5 = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#ec4647"


def style():
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "savefig.dpi": 150,
        "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
        "axes.edgecolor": AXIS, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK2, "ytick.color": INK2,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
        "axes.titleweight": "bold", "legend.frameon": False,
        "lines.linewidth": 1.6, "axes.spines.top": False, "axes.spines.right": False,
    })


def save_fig(fig, name):
    path = os.path.join(HERE, name)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("  wrote", name)


def load_results():
    if os.path.exists(RESULTS):
        with open(RESULTS) as fh:
            return json.load(fh)
    return {}


def to_builtin(o):
    if isinstance(o, dict):
        return {k: to_builtin(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_builtin(v) for v in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return to_builtin(o.tolist())
    return o


def save_results(section, data):
    res = load_results()
    res[section] = to_builtin(data)
    res["_meta"] = dict(
        generated_by="run_all.py", numpy=np.__version__,
        devices=dict(medium=MEDIUM.describe(), iter_like=ITER.describe()),
        note="All values are simulation outputs or analytic formulas evaluated "
             "for these representative parameters. SI units unless noted.")
    with open(RESULTS, "w") as fh:
        json.dump(res, fh, indent=1)
    print("  results.json updated:", section)


def circle_fit(x, y):
    """Algebraic (Kasa) circle fit; returns centre and radius."""
    A = np.c_[2 * x, 2 * y, np.ones_like(x)]
    b = x * x + y * y
    cx, cy, c = np.linalg.lstsq(A, b, rcond=None)[0]
    return cx, cy, np.sqrt(c + cx * cx + cy * cy)


def running_mean(a, w):
    if w < 2:
        return a.copy()
    c = np.cumsum(np.insert(a, 0, 0.0))
    out = (c[w:] - c[:-w]) / w
    pad = (len(a) - len(out)) // 2
    return np.concatenate([np.full(pad, np.nan), out, np.full(len(a) - len(out) - pad, np.nan)])


def gyro_avg(a, w):
    """Two passes of a w-sample running mean (triangular filter): removes the
    gyration ripple even when the local gyro-period drifts from w samples."""
    first = running_mean(a, w)
    out = np.full_like(first, np.nan)
    ok = np.where(np.isfinite(first))[0]
    out[ok] = running_mean(first[ok], w)
    return out


# ================================================================== 1. gyration
def rk4_lorentz_uniform(x, v, Om_vec, dt, nsteps, save_every):
    """Classical RK4 on dv/dt = v x Omega (uniform B), for contrast with Boris."""
    def acc(v):
        return np.cross(v, Om_vec)
    E = []
    for n in range(nsteps):
        k1v = acc(v); k1x = v
        k2v = acc(v + 0.5 * dt * k1v); k2x = v + 0.5 * dt * k1v
        k3v = acc(v + 0.5 * dt * k2v); k3x = v + 0.5 * dt * k2v
        k4v = acc(v + dt * k3v); k4x = v + dt * k3v
        v = v + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        x = x + dt / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        if (n + 1) % save_every == 0:
            E.append(v @ v)
    return np.array(E)


def run_gyration():
    print("[1] uniform-field gyration and drift validation")
    m, Q = ob.SPECIES["deuteron"]
    B0 = 2.0
    field = ob.UniformField(B0)
    E = 10 * ob.KEV
    v = ob.speed_from_energy(E, m)
    lam = 0.3
    vpar, vperp = lam * v, v * np.sqrt(1 - lam ** 2)
    Om = ob.gyro_frequency(Q, B0, m)
    Tg = 2 * np.pi / Om
    rho = m * vperp / (Q * B0)
    res = dict(species="deuteron", E_keV=10.0, B_T=B0, pitch_vpar_over_v=lam,
               Omega_analytic_rad_s=Om, T_gyro_s=Tg, rho_analytic_m=rho)

    # ---- convergence in dt
    nper_list = [8, 12, 16, 24, 32, 48, 64, 96, 128]
    conv = []
    keep = None
    for nper in nper_list:
        dt = Tg / nper
        x0, v0 = ob.fo_from_gc(field, np.zeros((1, 3)), vpar, vperp, 0.0, m, Q)
        o = ob.boris_push(field, x0, v0, m, Q, dt, nper * 50, save_every=1)
        X, V, t = o["x"][:, 0], o["v"][:, 0], o["t"]
        ang = np.unwrap(np.arctan2(V[:, 1], V[:, 0]))
        Om_meas = -np.polyfit(t, ang, 1)[0]
        Xi = X - 0.5 * dt * V                         # integer-step positions
        _, _, r_int = circle_fit(Xi[:, 0], Xi[:, 1])
        _, _, r_half = circle_fit(X[:, 0], X[:, 1])
        conv.append(dict(steps_per_gyro=nper, Omega_dt=Om * dt,
                         freq_rel_err=Om_meas / Om - 1,
                         freq_rel_err_boris_formula=ob.boris_frequency(Om, dt) / Om - 1,
                         radius_int_rel_err=r_int / rho - 1,
                         radius_int_rel_err_formula=np.sqrt(1 + (0.5 * Om * dt) ** 2) - 1,
                         radius_half_rel_err=r_half / rho - 1))
        if nper == 16:
            keep = (X.copy(), Xi.copy(), dt)
    res["convergence"] = conv
    c32 = [c for c in conv if c["steps_per_gyro"] == 32][0]
    res["at_32_steps_per_gyro"] = c32
    # empirical order of accuracy from the two finest resolutions
    e = np.array([abs(c["freq_rel_err"]) for c in conv])
    h = np.array([c["Omega_dt"] for c in conv])
    res["freq_error_order"] = float(np.polyfit(np.log(h), np.log(e), 1)[0])

    # ---- long-time energy: Boris vs classical RK4 (same dt)
    nper = 32
    dt = Tg / nper
    n_orbits = 10000
    x0, v0 = ob.fo_from_gc(field, np.zeros((1, 3)), vpar, vperp, 0.0, m, Q)
    t0 = time.time()
    o = ob.boris_push(field, x0, v0, m, Q, dt, nper * n_orbits, save_every=nper)
    t_boris = time.time() - t0
    Eb = 0.5 * m * (o["v"][:, 0] ** 2).sum(-1)
    E0 = 0.5 * m * (v0[0] ** 2).sum()
    dEb = Eb / E0 - 1
    n_rk = 2000
    # acceleration (Q/m) v x B = v x (Omega z_hat) for B along +z
    Erk = rk4_lorentz_uniform(x0[0], v0[0], np.array([0.0, 0.0, Om]),
                              dt, nper * n_rk, nper)
    dErk = Erk / (v0[0] @ v0[0]) - 1
    res["energy"] = dict(steps_per_gyro=nper, n_gyro_orbits=n_orbits,
                         boris_max_abs_rel_err=float(np.max(np.abs(dEb))),
                         boris_wall_s=t_boris,
                         rk4_n_gyro_orbits=n_rk,
                         rk4_final_rel_err=float(dErk[-1]),
                         rk4_rel_err_per_orbit=float(dErk[-1] / n_rk))

    # ---- relativistic option: 3.5 MeV alpha in 5.3 T
    ma, Qa = ob.SPECIES["alpha"]
    Ea = 3.5e3 * ob.KEV
    va = ob.speed_from_energy(Ea, ma, relativistic=True)
    gam = 1 + Ea / (ma * ob.C_LIGHT ** 2)
    fa = ob.UniformField(5.3)
    Om_a = ob.gyro_frequency(Qa, 5.3, ma, gam)
    dta = 2 * np.pi / Om_a / 32
    xa, vva = ob.fo_from_gc(fa, np.zeros((1, 3)), 0.0, va, 0.0, ma, Qa, gam)
    oa = ob.boris_push(fa, xa, vva, ma, Qa, dta, 32 * 50, relativistic=True)
    ang = np.unwrap(np.arctan2(oa["v"][:, 0, 1], oa["v"][:, 0, 0]))
    Om_meas = -np.polyfit(oa["t"], ang, 1)[0]
    res["relativistic_alpha"] = dict(
        E_MeV=3.5, B_T=5.3, gamma=gam, v_over_c=va / ob.C_LIGHT,
        Omega_rel_analytic=Om_a,
        rel_err_vs_boris_formula=Om_meas / ob.boris_frequency(Om_a, dta) - 1,
        nonrel_freq_shift=gam - 1)

    # ---- grad-B + curvature drift in a pure toroidal (vacuum) field
    tor = ob.Tokamak(MEDIUM.R0, MEDIUM.a, MEDIUM.B0, 1.0, 4.0, poloidal=False)
    lams = np.array([0.0, 0.3, 0.5, 0.7, 0.9])
    Rst = MEDIUM.R0
    Bst = tor.Bmag(Rst, 0.0)
    Xgc = np.tile([Rst, 0.0, 0.0], (len(lams), 1))
    vp_, vq_ = lams * v, v * np.sqrt(1 - lams ** 2)
    x0, v0 = ob.fo_from_gc(tor, Xgc, vp_, vq_, 0.0, m, Q)
    Tg0 = 2 * np.pi / ob.gyro_frequency(Q, Bst, m)
    dt = Tg0 / 40
    o = ob.boris_push(tor, x0, v0, m, Q, dt, 40 * 300, save_every=4)
    G = ob.guiding_center_from_fo(tor, o["x"], o["v"], m, Q)
    Rg, _, Zg = ob.cart_to_cyl(G)
    # gyro-average GC estimate over whole gyro-periods (10 samples per gyro)
    drift = []
    for j in range(len(lams)):
        vz = np.polyfit(o["t"], Zg[:, j], 1)[0]
        Rm = Rg[:, j].mean()
        vth = ob.gradB_curv_drift_vacuum(m, Q, vp_[j], vq_[j], tor.Bmag(Rm, 0.0), Rm)
        drift.append(dict(pitch=float(lams[j]), vd_measured=vz, vd_analytic=vth,
                          rel_err=vz / vth - 1))
    # energy scan at pitch 0.5: error should shrink with rho / R
    scan = []
    for EkeV in [1.0, 10.0, 100.0, 1000.0]:
        vv = ob.speed_from_energy(EkeV * ob.KEV, m)
        x0, v0 = ob.fo_from_gc(tor, np.array([[Rst, 0, 0]]), 0.5 * vv,
                               vv * np.sqrt(0.75), 0.0, m, Q)
        o2 = ob.boris_push(tor, x0, v0, m, Q, dt, 40 * 200, save_every=4)
        G2 = ob.guiding_center_from_fo(tor, o2["x"], o2["v"], m, Q)
        R2, _, Z2 = ob.cart_to_cyl(G2)
        vz = np.polyfit(o2["t"], Z2[:, 0], 1)[0]
        Rm = R2[:, 0].mean()
        vth = ob.gradB_curv_drift_vacuum(m, Q, 0.5 * vv, vv * np.sqrt(0.75),
                                         tor.Bmag(Rm, 0.0), Rm)
        scan.append(dict(E_keV=EkeV, rho_over_R=m * vv * np.sqrt(0.75) / (Q * Bst) / Rst,
                         vd_measured=vz, vd_analytic=vth, rel_err=vz / vth - 1))
    res["drift_vacuum_toroidal"] = dict(R_m=Rst, B_T=Bst, E_keV=10.0, steps_per_gyro=40,
                                        n_gyro=300, pitch_scan=drift, energy_scan=scan)

    # ---- figure
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 8.6))
    X, Xi, dtk = keep
    a = ax[0, 0]
    th = np.linspace(0, 2 * np.pi, 400)
    cx, cy, _ = circle_fit(X[:, 0], X[:, 1])
    a.plot((cx + rho * np.cos(th)) * 1e3, (cy + rho * np.sin(th)) * 1e3, color=INK2,
           lw=1.2, ls="--", label=r"analytic circle, $\rho = m v_\perp/(qB)$")
    n1 = 17
    a.plot(Xi[:n1, 0] * 1e3, Xi[:n1, 1] * 1e3, "o", color=C1, ms=6,
           label="Boris positions $x_n$ (16 steps/gyro)")
    a.plot(X[:n1, 0] * 1e3, X[:n1, 1] * 1e3, "s", color=C2, ms=4.5,
           label=r"time-centred $x_{n+1/2}$")
    a.set_aspect("equal")
    a.set_xlabel("x (mm)")
    a.set_ylabel("y (mm)")
    a.set_title("(a) 10 keV deuteron, B = 2 T")
    a.legend(loc="lower left", fontsize=8)
    lim = rho * 1e3 * 1.45
    a.set_xlim(cx * 1e3 - lim, cx * 1e3 + lim)
    a.set_ylim(cy * 1e3 - lim * 1.25, cy * 1e3 + lim)

    a = ax[0, 1]
    hh = np.array([c["Omega_dt"] for c in conv])
    hf = np.linspace(hh.min() * 0.9, hh.max() * 1.1, 100)
    a.loglog(hf, np.abs(ob.boris_frequency(Om, hf / Om) / Om - 1), color=C1, lw=1.2,
             label=r"Boris theory: $2\arctan(\Omega\Delta t/2)/\Delta t$")
    a.loglog(hh, [abs(c["freq_rel_err"]) for c in conv], "o", color=C1, ms=6,
             label="measured frequency error")
    a.loglog(hf, np.sqrt(1 + (0.5 * hf) ** 2) - 1, color=C2, lw=1.2,
             label=r"theory: $\sqrt{1+(\Omega\Delta t/2)^2}-1$")
    a.loglog(hh, [abs(c["radius_int_rel_err"]) for c in conv], "s", color=C2, ms=5,
             label="measured radius error ($x_n$)")
    a.set_xlabel(r"$\Omega\,\Delta t$ (rad per step)")
    a.set_ylabel("relative error")
    a.set_title("(b) gyrofrequency and radius vs step size")
    a.legend(fontsize=8, loc="upper left")
    a.text(0.97, 0.04, "half-step positions: radius error\n" +
           r"max $|\Delta\rho/\rho|$ = %.1e (round-off)" %
           max(abs(c["radius_half_rel_err"]) for c in conv),
           transform=a.transAxes, ha="right", va="bottom", fontsize=8, color=INK2)

    a = ax[1, 0]
    tt = np.arange(1, len(dEb) + 1)
    a.semilogy(tt, np.abs(dEb) + 1e-17, color=C1, lw=1.0, label="Boris")
    trk = np.arange(1, len(dErk) + 1)
    a.semilogy(trk, np.abs(dErk), color=C2, lw=1.4, label="classical RK4, same step")
    a.set_xlabel("gyro-orbits")
    a.set_ylabel(r"$|\Delta E / E_0|$")
    a.set_title("(c) energy error, 32 steps per gyro-orbit")
    a.legend(fontsize=8, loc="center right")
    a.set_ylim(1e-17, 1.0)

    a = ax[1, 1]
    lam_f = np.linspace(0, 0.95, 100)
    vth_f = ob.gradB_curv_drift_vacuum(m, Q, lam_f * v, v * np.sqrt(1 - lam_f ** 2), Bst, Rst)
    a.plot(lam_f, vth_f / 1e3, color=INK2, lw=1.2, ls="--",
           label=r"$v_d = m(v_\parallel^2 + v_\perp^2/2)/(qBR)$")
    a.plot([d["pitch"] for d in drift], [d["vd_measured"] / 1e3 for d in drift], "o",
           color=C1, ms=7, label="Boris, fitted vertical GC drift")
    a.set_xlabel(r"pitch $v_\parallel / v$")
    a.set_ylabel("vertical drift speed (km/s)")
    a.set_title(r"(d) $\nabla B$ + curvature drift, $B_\phi \propto 1/R$")
    a.legend(fontsize=8, loc="upper left")
    worst = max(abs(d["rel_err"]) for d in drift)
    a.text(0.97, 0.05, "10 keV D at R = %.1f m\nmax relative error %.1e" % (Rst, worst),
           transform=a.transAxes, ha="right", va="bottom", fontsize=8, color=INK2)
    fig.suptitle("Full-orbit Boris pusher: validation against analytic results",
                 fontsize=12, fontweight="bold", y=0.995)
    fig.tight_layout()
    save_fig(fig, "gyration_validation.png")
    save_results("gyration_validation", res)
    return res



# ================================================================== 2. tokamak orbits
def orbit_setup(tok, E_keV, r0, lam, species="deuteron"):
    m, Q = ob.SPECIES[species]
    v = ob.speed_from_energy(E_keV * ob.KEV, m)
    R = tok.R0 + r0
    B = float(tok.Bmag(R, 0.0))
    lam = np.atleast_1d(lam).astype(float)
    vpar = lam * v
    vperp = v * np.sqrt(1 - lam ** 2)
    mu = m * vperp ** 2 / (2 * B)
    return m, Q, v, R, B, vpar, vperp, mu


def theory_for_orbit(tok, r0, E_keV, lam, species="deuteron"):
    m, Q, v, R, B, vpar, vperp, mu = orbit_setup(tok, E_keV, r0, lam, species)
    vpar, vperp, mu = float(vpar[0]), float(vperp[0]), float(mu[0])
    eps = r0 / tok.R0
    E0, P0 = ob.gc_invariants(tok, np.array(R), np.array(0.0), vpar, mu, m, Q)
    out = dict(E_keV=E_keV, r0=r0, eps=eps, q=float(tok.q_of_r(r0)), pitch=lam,
               lambda_c=float(ob.trapped_boundary_midplane(eps)),
               rho_m=m * v / (Q * tok.B0), rho_at_launch_m=m * vperp / (Q * B))
    if lam < out["lambda_c"]:
        out["trapped"] = True
        out["tau_b_zow"] = ob.bounce_period_zow(tok, r0, v, mu, m)
        out["tau_b_elliptic"] = float(ob.bounce_period_elliptic(tok, r0, vpar, vperp))
        out["tau_b_deep"] = float(ob.bounce_period_deep(tok, r0, vperp))
        out["k2_elliptic"] = vpar ** 2 / (2 * eps * vperp ** 2)
        out["width_scaling_q_rho_over_sqrt_eps"] = float(ob.banana_width_scaling(tok, r0, v, m, Q))
        out["width_pphi_first_order"] = float(ob.banana_width_pphi(tok, r0, vpar, m, Q))
        Rb = ob.midplane_root_from_invariants(tok, P0, E0, mu, m, Q, -np.sign(vpar),
                                              tok.R0 + 1e-3, tok.R0 + tok.a * 1.2, R)
        out["width_invariants"] = abs(R - Rb)
    else:
        out["trapped"] = False
        out["tau_t_zow"] = ob.transit_period_zow(tok, r0, v, mu, m)
        out["shift_first_order"] = float(ob.passing_shift_pphi(tok, r0, vpar, m, Q))
        Ri = ob.midplane_root_from_invariants(tok, P0, E0, mu, m, Q, np.sign(vpar),
                                              tok.R0 - 1.2 * tok.a, tok.R0 - 1e-3,
                                              tok.R0 - r0)
        out["shift_invariants"] = 0.5 * (R + Ri) - tok.R0
    return out


def draw_flux_surfaces(a, tok, rs=(0.1, 0.2, 0.3, 0.4, 0.5), label=True):
    th = np.linspace(0, 2 * np.pi, 300)
    for i, r in enumerate(rs):
        a.plot(tok.R0 + r * np.cos(th), r * np.sin(th), color=AXIS, lw=0.7,
               ls="-" if r < tok.a else "-", zorder=1,
               label="flux surfaces r = 0.1 to 0.5 m" if (label and i == 0) else None)
    a.plot(tok.R0, 0, "+", color=INK2, ms=8, zorder=2)


def run_orbits():
    print("[2] passing and banana orbits in the medium tokamak")
    tok = MEDIUM
    E_keV, r0 = 10.0, 0.25
    lam_t, lam_p = 0.3, 0.8
    m, Q, v, R, B, vpar, vperp, mu = orbit_setup(tok, E_keV, r0, [lam_t, lam_p])
    th_t = theory_for_orbit(tok, r0, E_keV, lam_t)
    th_p = theory_for_orbit(tok, r0, E_keV, lam_p)
    tau = th_t["tau_b_zow"]
    T = 10 * tau

    # ---- guiding-center run
    dt_gc = tau / 2000
    t0 = time.time()
    g = ob.gc_push(tok, np.full(2, R), np.zeros(2), np.zeros(2), vpar, mu, m, Q,
                   dt_gc, int(round(T / dt_gc)))
    wall_gc = time.time() - t0
    # ---- full-orbit run (same initial guiding centres, gyrophase 0)
    Tg = 2 * np.pi / ob.gyro_frequency(Q, B, m)
    nper = 40
    dt_fo = Tg / nper
    x0, v0 = ob.fo_from_gc(tok, np.array([[R, 0, 0], [R, 0, 0]]), vpar, vperp, 0.0, m, Q)
    t0 = time.time()
    sv = 4
    o = ob.boris_push(tok, x0, v0, m, Q, dt_fo, int(round(T / dt_fo)), save_every=sv)
    wall_fo = time.time() - t0
    G = ob.guiding_center_from_fo(tok, o["x"], o["v"], m, Q)
    Rg, phg, Zg = ob.cart_to_cyl(G)
    Rp, php, Zp = ob.cart_to_cyl(o["x"])

    bm_fo = ob.banana_metrics(o["t"], Rg[:, 0], Zg[:, 0], tok.R0)
    bm_gc = ob.banana_metrics(g["t"], g["R"][:, 0], g["Z"][:, 0], tok.R0)
    pm_fo = ob.passing_metrics(o["t"], Rg[:, 1], Zg[:, 1], tok.R0)
    pm_gc = ob.passing_metrics(g["t"], g["R"][:, 1], g["Z"][:, 1], tok.R0)

    def strip(d):
        return {k: v for k, v in d.items() if not isinstance(v, np.ndarray)}

    trapped = dict(theory=th_t, full_orbit=strip(bm_fo), guiding_center=strip(bm_gc))
    trapped["compare"] = dict(
        tau_b_fo_over_zow=bm_fo["tau_b"] / th_t["tau_b_zow"],
        tau_b_fo_over_elliptic=bm_fo["tau_b"] / th_t["tau_b_elliptic"],
        tau_b_fo_over_deep=bm_fo["tau_b"] / th_t["tau_b_deep"],
        tau_b_gc_over_fo=bm_gc["tau_b"] / bm_fo["tau_b"],
        width_fo_over_pphi_first_order=bm_fo["width"] / th_t["width_pphi_first_order"],
        width_fo_over_invariants=bm_fo["width"] / th_t["width_invariants"],
        width_fo_over_scaling=bm_fo["width"] / th_t["width_scaling_q_rho_over_sqrt_eps"],
        width_gc_over_fo=bm_gc["width"] / bm_fo["width"])
    passing = dict(theory=th_p, full_orbit=pm_fo, guiding_center=pm_gc)
    passing["compare"] = dict(
        tau_t_fo_over_zow=pm_fo["tau_t"] / th_p["tau_t_zow"],
        shift_fo_over_first_order=pm_fo["shift"] / th_p["shift_first_order"],
        shift_fo_over_invariants=pm_fo["shift"] / th_p["shift_invariants"],
        shift_gc_over_fo=pm_gc["shift"] / pm_fo["shift"])

    # toroidal precession of the banana (GC), radians per bounce
    tu = bm_gc["t_up"]
    ph_up = np.interp(tu, g["t"], g["phi"][:, 0])
    trapped["guiding_center"]["precession_rad_per_bounce"] = float(np.mean(np.diff(ph_up)))

    # ---- conservation diagnostics
    Ef, muf, Pf, _ = ob.fo_invariants(tok, o["x"], o["v"], m, Q)
    Eg, Pg = ob.gc_invariants(tok, g["R"], g["Z"], g["vpar"], mu, m, Q)
    w = nper // sv
    cons = dict(T_sim_s=T, n_bounces_trapped=T / tau, fo_steps_per_gyro=nper,
                fo_dt_s=dt_fo, gc_dt_s=dt_gc, fo_wall_s=wall_fo, gc_wall_s=wall_gc,
                fo_steps=int(round(T / dt_fo)), gc_steps=int(round(T / dt_gc)))
    for j, nm in enumerate(["trapped", "passing"]):
        mu_avg = gyro_avg(muf[:, j], w)
        ok = np.isfinite(mu_avg)
        nb = int(len(mu_avg) / (T / tau))  # samples per bounce (trapped timescale)
        first = np.nanmean(mu_avg[w:nb])
        last = np.nanmean(mu_avg[-nb:-w])
        dP = Pf[:, j] - Pf[0, j]
        dPa = gyro_avg(dP, w)
        cons[nm] = dict(
            fo_energy_max_rel_err=float(np.max(np.abs(Ef[:, j] / Ef[0, j] - 1))),
            gc_energy_max_rel_err=float(np.max(np.abs(Eg[:, j] / Eg[0, j] - 1))),
            fo_mu_raw_ptp_rel=float(np.ptp(muf[:, j]) / mu[j]),
            fo_mu_gyroavg_ptp_rel=float(np.ptp(mu_avg[ok]) / mu[j]),
            fo_mu_gyroavg_secular_rel=float((last - first) / mu[j]),
            fo_Pphi_max_rel_err=float(np.max(np.abs(dP)) / abs(Pf[0, j])),
            fo_Pphi_secular_rel=float((np.mean(dP[-nb:]) - np.mean(dP[:nb])) / abs(Pf[0, j])),
            fo_Pphi_gyroavg_ptp_rel=float(np.nanmax(dPa) - np.nanmin(dPa)) / abs(Pf[0, j]),
            fo_Pphi_equiv_dr_m=float(np.max(np.abs(dP)) / (Q * tok.dpsi_dr(r0))),
            gc_Pphi_max_rel_err=float(np.max(np.abs(Pg[:, j] / Pg[0, j] - 1))),
            Pphi0=float(Pf[0, j]))

    # dt convergence of the FO invariants (trapped particle, one bounce)
    convs = []
    for nps in [10, 20, 40, 80]:
        dtc = Tg / nps
        oc = ob.boris_push(tok, x0[:1], v0[:1], m, Q, dtc, int(round(1.05 * tau / dtc)),
                           save_every=1)
        Ec, muc, Pc, _ = ob.fo_invariants(tok, oc["x"], oc["v"], m, Q)
        mua = gyro_avg(muc[:, 0], nps)
        convs.append(dict(steps_per_gyro=nps,
                          Pphi_max_rel_err=float(np.max(np.abs(Pc[:, 0] / Pc[0, 0] - 1))),
                          mu_gyroavg_ptp_rel=float(np.nanmax(mua) / np.nanmin(mua) - 1),
                          energy_max_rel_err=float(np.max(np.abs(Ec[:, 0] / Ec[0, 0] - 1)))))
    cons["fo_dt_convergence_trapped_one_bounce"] = convs

    # ---- finite-orbit-width scan (GC): how theory agreement depends on energy
    fow = []
    for Ek in [0.3, 1.0, 3.0, 10.0, 30.0, 100.0]:
        th = theory_for_orbit(tok, r0, Ek, lam_t)
        mm, QQ, vv, RR, BB, vp1, vq1, mu1 = orbit_setup(tok, Ek, r0, [lam_t])
        tz = th["tau_b_zow"]
        gg = ob.gc_push(tok, [RR], [0.0], [0.0], vp1, mu1, mm, QQ, tz / 1500,
                        int(3.3 * 1500))
        bb = ob.banana_metrics(gg["t"], gg["R"][:, 0], gg["Z"][:, 0], tok.R0)
        fow.append(dict(E_keV=Ek, rho_m=th["rho_m"], width_m=bb["width"],
                        tau_b_s=bb["tau_b"], tau_b_zow_s=tz,
                        tau_ratio=bb["tau_b"] / tz,
                        width_over_pphi_first_order=bb["width"] / th["width_pphi_first_order"],
                        width_over_scaling=bb["width"] / th["width_scaling_q_rho_over_sqrt_eps"],
                        width_over_r0=bb["width"] / r0))
    save_results("tokamak_orbits", dict(device=tok.describe(), species="deuteron",
                                        trapped=trapped, passing=passing,
                                        finite_orbit_width_scan=fow))
    save_results("conservation", cons)

    # ---- figure: passing vs banana
    fig = plt.figure(figsize=(12.5, 6.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], hspace=0.42, wspace=0.22)
    a = fig.add_subplot(gs[:, 0])
    draw_flux_surfaces(a, tok)
    a.plot(Rp[:, 1], Zp[:, 1], color=C1, lw=0.35, alpha=0.35)
    a.plot(Rp[:, 0], Zp[:, 0], color=C2, lw=0.35, alpha=0.35)
    a.plot(g["R"][:, 1], g["Z"][:, 1], color=C1, lw=2.0,
           label=r"passing, $v_\parallel/v$ = %.1f" % lam_p)
    a.plot(g["R"][:, 0], g["Z"][:, 0], color=C2, lw=2.0,
           label=r"trapped (banana), $v_\parallel/v$ = %.1f" % lam_t)
    a.plot(R, 0, "o", color=INK, ms=6, zorder=5, label="launch point (outboard midplane)")
    a.set_aspect("equal")
    a.set_xlabel("R (m)")
    a.set_ylabel("Z (m)")
    a.set_title("(a) poloidal projection, 10 keV deuterons")
    a.legend(loc="upper left", fontsize=8.5, bbox_to_anchor=(0.0, 1.0))
    a.set_xlim(tok.R0 - 0.58, tok.R0 + 0.58)
    a.set_ylim(-0.6, 0.72)
    a.text(0.98, 0.02, "thin lines: full orbit (gyration visible)\nbold: guiding-center pusher\n"
           "R0 = %.1f m, a = %.1f m, B0 = %.0f T, q = %.0f to %.0f" %
           (tok.R0, tok.a, tok.B0, tok.q0, tok.qa),
           transform=a.transAxes, ha="right", va="bottom", fontsize=8, color=INK2)

    a = fig.add_subplot(gs[0, 1])
    sel = o["t"] < 1.02 * tau
    a.plot(Rp[sel, 0], Zp[sel, 0], color=C2, lw=0.5, alpha=0.5, label="full orbit")
    a.plot(Rg[sel, 0], Zg[sel, 0], color=C2, lw=2.0, label="its guiding center")
    th_ = np.linspace(-0.9, 0.9, 200)
    a.plot(tok.R0 + r0 * np.cos(th_), r0 * np.sin(th_), color=AXIS, lw=0.9, ls="--",
           label="launch flux surface")
    Ru, Rd = bm_fo["R_up"][0], bm_fo["R_down"][0]
    a.annotate("", xy=(Ru, -0.012), xytext=(Rd, -0.012),
               arrowprops=dict(arrowstyle="<->", color=INK, lw=1.0))
    a.text(max(Ru, Rd) + 0.012, -0.012, "w = %.1f cm" % (100 * bm_fo["width"]), ha="left",
           va="center", fontsize=9, bbox=dict(fc="white", ec="none", pad=1.5))
    a.set_aspect("equal")
    a.set_xlabel("R (m)")
    a.set_ylabel("Z (m)")
    a.set_xlim(1.60, 2.08)
    a.set_title("(b) one banana, width at the midplane")
    a.legend(fontsize=7.5, loc="center left")

    a = fig.add_subplot(gs[1, 1])
    Ek = np.array([f["E_keV"] for f in fow])
    a.semilogx(Ek, [f["tau_ratio"] for f in fow], "o-", color=C1, ms=6,
               label=r"bounce period / zero-width theory")
    a.semilogx(Ek, [f["width_over_pphi_first_order"] for f in fow], "s-", color=C2, ms=6,
               label=r"width / first-order $P_\phi$ estimate")
    a.axhline(1.0, color=INK2, lw=1.0, ls="--")
    a.set_xlabel("deuteron energy (keV), pitch 0.3, r = 0.25 m")
    a.set_ylabel("measured / theory")
    a.set_title("(c) agreement improves as orbits shrink")
    a.legend(fontsize=8, loc="lower left")
    save_fig(fig, "passing_vs_banana.png")

    # ---- figure: 3D path
    fig = plt.figure(figsize=(12, 5.6))
    a = fig.add_subplot(1, 2, 1, projection="3d")
    uu, vv_ = np.meshgrid(np.linspace(0, 2 * np.pi, 49), np.linspace(0, 2 * np.pi, 19))
    Xs = (tok.R0 + tok.a * np.cos(vv_)) * np.cos(uu)
    Ys = (tok.R0 + tok.a * np.cos(vv_)) * np.sin(uu)
    Zs = tok.a * np.sin(vv_)
    a.plot_wireframe(Xs, Ys, Zs, color=AXIS, lw=0.35, alpha=0.6)
    tp = pm_fo["tau_t"]
    selp = o["t"] < 1.0 * tp
    tu0 = bm_fo["t_up"]
    selb = (o["t"] >= tu0[0]) & (o["t"] <= tu0[1])
    xx = o["x"]
    a.plot(xx[selp, 1, 0], xx[selp, 1, 1], xx[selp, 1, 2], color=C1, lw=1.3,
           label="passing (one poloidal transit)")
    a.plot(xx[selb, 0, 0], xx[selb, 0, 1], xx[selb, 0, 2], color=C2, lw=1.3,
           label="banana (one bounce)")
    a.set_xlabel("x (m)")
    a.set_ylabel("y (m)")
    a.set_zlabel("z (m)")
    a.set_box_aspect((1, 1, 0.3))
    a.view_init(elev=28, azim=-60)
    a.set_title("(a) full-orbit paths, 10 keV deuterons")
    a.legend(loc="upper left", fontsize=8)
    a.xaxis.pane.set_alpha(0.0); a.yaxis.pane.set_alpha(0.0); a.zaxis.pane.set_alpha(0.0)
    a = fig.add_subplot(1, 2, 2)
    phc = np.linspace(0, 2 * np.pi, 300)
    for rr in (tok.R0 - tok.a, tok.R0 + tok.a):
        a.plot(rr * np.cos(phc), rr * np.sin(phc), color=AXIS, lw=0.9)
    a.plot(xx[selp, 1, 0], xx[selp, 1, 1], color=C1, lw=1.3, label="passing, one poloidal transit")
    a.plot(xx[selb, 0, 0], xx[selb, 0, 1], color=C2, lw=1.3, label="banana, one bounce")
    pre = trapped["guiding_center"]["precession_rad_per_bounce"]
    a.plot(xx[0, 0, 0], xx[0, 0, 1], "o", color=INK, ms=5, label="launch point")
    a.set_aspect("equal")
    a.set_xlabel("x (m)")
    a.set_ylabel("y (m)")
    a.set_title("(b) top view: the banana reverses toroidally at its tips")
    a.legend(fontsize=8, loc="center")
    a.text(0.02, 0.02, "toroidal precession of the banana:\n%.3f rad (%.1f deg) per bounce" %
           (pre, np.degrees(pre)), transform=a.transAxes, fontsize=8, color=INK2)
    fig.tight_layout()
    save_fig(fig, "orbit_3d.png")

    # ---- figure: conservation
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.8))
    tb = o["t"] / tau
    tgb = g["t"] / tau
    a = ax[0, 0]
    a.semilogy(tb, np.abs(Ef[:, 0] / Ef[0, 0] - 1) + 1e-17, color=C1, lw=0.8,
               label="full orbit (Boris)")
    a.semilogy(tgb, np.abs(Eg[:, 0] / Eg[0, 0] - 1) + 1e-17, color=C2, lw=1.2,
               label="guiding center (RK4)")
    a.set_ylim(1e-17, 1e-10)
    a.set_xlabel(r"time / bounce period $\tau_b$")
    a.set_ylabel(r"$|\Delta E / E_0|$")
    a.set_title("(a) energy, trapped deuteron")
    a.legend(fontsize=8, loc="upper left")
    a = ax[0, 1]
    mu_avg = gyro_avg(muf[:, 0], w)
    a.plot(tb, muf[:, 0] / mu[0] - 1, color="#9dc8f7", lw=0.3)
    a.plot([], [], color="#9dc8f7", lw=4, label=r"instantaneous $m v_\perp^2/2B$ (gyration)")
    a.plot(tb, mu_avg / mu[0] - 1, color=C1, lw=1.6, label="gyro-averaged")
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xlabel(r"time / $\tau_b$")
    a.set_ylabel(r"$\mu / \mu_0 - 1$")
    a.set_title(r"(b) magnetic moment $\mu$ (full orbit)")
    a.legend(fontsize=8, loc="lower left")
    a = ax[1, 0]
    dP0 = (Pf[:, 0] - Pf[0, 0]) / abs(Pf[0, 0])
    a.plot(tb, dP0, color="#9dc8f7", lw=0.3)
    a.plot([], [], color="#9dc8f7", lw=4, label="full orbit, instantaneous")
    a.plot(tb, gyro_avg(dP0, w), color=C1, lw=1.6, label="full orbit, gyro-averaged")
    a.plot(tgb, Pg[:, 0] / Pg[0, 0] - 1, color=C2, lw=1.4, label="guiding center (RK4)")
    a.text(0.98, 0.04, "trapped deuteron; passing particle: max %.1e" %
           cons["passing"]["fo_Pphi_max_rel_err"], transform=a.transAxes, ha="right",
           fontsize=8, color=INK2)
    a.set_xlabel(r"time / $\tau_b$")
    a.set_ylabel(r"$\Delta P_\phi / |P_{\phi 0}|$")
    a.set_title(r"(c) toroidal canonical momentum $P_\phi = m R v_\phi - q\psi$")
    a.legend(fontsize=8, loc="upper right", ncol=1, frameon=True, framealpha=0.9,
             edgecolor="none")
    a.set_ylim(-1.6e-5, 1.3e-5)
    a = ax[1, 1]
    nps = np.array([c["steps_per_gyro"] for c in convs])
    a.loglog(nps, [c["Pphi_max_rel_err"] for c in convs], "o-", color=C1, ms=6,
             label=r"max $|\Delta P_\phi / P_{\phi 0}|$")
    a.loglog(nps, [c["mu_gyroavg_ptp_rel"] for c in convs], "s-", color=C2, ms=6,
             label=r"gyro-averaged $\mu$ variation (peak to peak)")
    ref = convs[0]["Pphi_max_rel_err"] * (nps / nps[0]) ** -2.0
    a.loglog(nps, ref, color=INK2, ls="--", lw=1.0, label=r"slope $-2$ reference")
    a.set_xlabel("Boris steps per gyro-period")
    a.set_ylabel("relative variation over one bounce")
    a.set_title("(d) step-size dependence (trapped, one bounce)")
    a.legend(fontsize=8, loc="lower left")
    a.text(0.98, 0.80, "the gyro-averaged $\\mu$ variation is physical\n(first-order $\\mu$ is not exact),"
           " so it does\nnot shrink with the step", transform=a.transAxes, ha="right",
           va="top", fontsize=8, color=INK2)
    fig.tight_layout()
    save_fig(fig, "conservation.png")

    # ---- web export: one banana bounce, one passing transit (GC pusher paths)
    def cut(tarr, Rarr, Zarr, parr, t_start, t_end, npts=280):
        s = (tarr >= t_start) & (tarr <= t_end)
        idx = np.linspace(0, s.sum() - 1, npts).round().astype(int)
        tt, RR, ZZ, PP = tarr[s][idx], Rarr[s][idx], Zarr[s][idx], parr[s][idx]
        return dict(t_us=np.round((tt - tt[0]) * 1e6, 4).tolist(),
                    R=np.round(RR, 5).tolist(), Z=np.round(ZZ, 5).tolist(),
                    phi=np.round(PP - PP[0], 5).tolist())
    tu_g = bm_gc["t_up"]
    ban = cut(g["t"], g["R"][:, 0], g["Z"][:, 0], g["phi"][:, 0], tu_g[0], tu_g[1])
    # the passing particle starts on the outboard midplane, so one transit is [0, tau_t]
    pas = cut(g["t"], g["R"][:, 1], g["Z"][:, 1], g["phi"][:, 1], 0.0, pm_gc["tau_t"])
    web = dict(
        description="Guiding-center paths of 10 keV deuterons in a circular "
                    "large-aspect-ratio tokamak (representative medium device). "
                    "R, Z in metres; phi in radians (unwrapped, starts at 0); t in microseconds. "
                    "Banana: one full bounce. Passing: one full poloidal transit.",
        device=tok.describe(),
        flux_surface_radii_m=[0.1, 0.2, 0.3, 0.4, 0.5],
        orbits=dict(
            passing=dict(pitch=lam_p, E_keV=E_keV, r0_m=r0, n_points=len(pas["R"]),
                         period_us=round(pm_gc["tau_t"] * 1e6, 3), **pas),
            banana=dict(pitch=lam_t, E_keV=E_keV, r0_m=r0, n_points=len(ban["R"]),
                        period_us=round(bm_gc["tau_b"] * 1e6, 3),
                        width_m=round(bm_gc["width"], 5), **ban)))
    with open(os.path.join(HERE, "orbits_for_web.json"), "w") as fh:
        json.dump(web, fh, separators=(",", ":"))
    print("  wrote orbits_for_web.json")
    # cache for the benchmark figure
    os.makedirs(os.path.join(HERE, "_dev"), exist_ok=True)
    np.savez_compressed(os.path.join(HERE, "_dev", "orbit_cache.npz"),
                        t_fo=o["t"], xp=o["x"], Rg=Rg, Zg=Zg, t_gc=g["t"], Rgc=g["R"],
                        Zgc=g["Z"], tau=tau, wall_fo=wall_fo, wall_gc=wall_gc)

# ================================================================== 3. trapped fraction
def sample_theta_volume(rng, eps, n):
    """Poloidal angles distributed like the volume element, weight (1 + eps cos theta)."""
    out = np.empty(0)
    while out.size < n:
        th = rng.uniform(-np.pi, np.pi, 2 * n)
        keep = rng.uniform(0, 1 + eps, 2 * n) < 1 + eps * np.cos(th)
        out = np.concatenate([out, th[keep]])
    return out[:n]


def critical_pitch(lam_grid, cls):
    """Midpoint between the largest |lambda| classified trapped and the
    smallest classified passing, on a sorted grid of one sign."""
    lam_grid = np.abs(lam_grid)
    trapped = lam_grid[cls == 1]
    passing = lam_grid[cls == 0]
    if len(trapped) == 0 or len(passing) == 0:
        return np.nan, np.nan
    hi_t, lo_p = trapped.max(), passing.min()
    return 0.5 * (hi_t + lo_p), abs(lo_p - hi_t)


def run_trapped():
    print("[3] trapped fraction vs inverse aspect ratio")
    tok = MEDIUM
    m, Q = ob.SPECIES["deuteron"]
    quick = "--quick" in sys.argv
    N = 1500 if quick else 4000
    eps_list = [0.03, 0.06, 0.10, 0.14, 0.18, 0.22, 0.26, 0.29]
    E_main = 0.1          # keV: small orbits, close to the zero-orbit-width limit
    rng = np.random.default_rng(2026)
    rows = []
    for eps in eps_list:
        r = eps * tok.R0
        q = float(tok.q_of_r(r))
        lc = float(ob.trapped_boundary_midplane(eps))
        row = dict(eps=eps, r_m=r, q=q, N=N, lambda_c_theory=lc,
                   theory_midplane=lc,
                   theory_surface_number_fraction=ob.trapped_number_fraction_surface(eps),
                   theory_simple_1p46=float(ob.trapped_fraction_simple(eps)))
        for EkeV in ([E_main, 1.0, 10.0]):
            v = ob.speed_from_energy(EkeV * ob.KEV, m)
            tau_fast = 2 * np.pi * q * tok.R0 / v
            tau_deep = tau_fast / np.sqrt(eps / 2)
            dt = tau_fast / 200
            t_max = 3.0 * tau_deep
            grid = np.concatenate([np.linspace(0.85 * lc, 1.15 * lc, 121),
                                   -np.linspace(0.85 * lc, 1.15 * lc, 121)])
            if EkeV == E_main:
                lam_mid = rng.uniform(-1, 1, N)
                lam_sur = rng.uniform(-1, 1, N)
                th_sur = sample_theta_volume(rng, eps, N)
                lam_all = np.concatenate([lam_mid, lam_sur, grid])
                th_all = np.concatenate([np.zeros(N), th_sur, np.zeros(grid.size)])
            else:
                lam_all = grid
                th_all = np.zeros(grid.size)
            t0 = time.time()
            cls = ob.classify_gc(tok, r, th_all, lam_all, EkeV * ob.KEV, m, Q, t_max, dt)
            wall = time.time() - t0
            g = cls[-grid.size:]
            lco, dco = critical_pitch(grid[:121], g[:121])
            lcc, dcc = critical_pitch(grid[121:], g[121:])
            tag = "%gkeV" % EkeV
            row["lambda_c_co_" + tag] = lco
            row["lambda_c_counter_" + tag] = lcc
            row["lambda_c_grid_spacing"] = dco
            row["wall_s_" + tag] = wall
            if EkeV == E_main:
                cm, cs = cls[:N], cls[N:2 * N]
                for nm, c in (("midplane", cm), ("surface", cs)):
                    dec = c >= 0
                    f = float(np.mean(c[dec] == 1))
                    row["frac_" + nm] = f
                    row["frac_" + nm + "_err"] = float(np.sqrt(f * (1 - f) / dec.sum()))
                    row["undecided_" + nm] = int((~dec).sum())
        rows.append(row)
        print("  eps %.2f: midplane %.4f (theory %.4f), surface %.4f (theory %.4f), "
              "lc co/ctr 0.1keV %.4f/%.4f 1keV %.4f/%.4f 10keV %.4f/%.4f (theory %.4f) undecided %d/%d" %
              (eps, row["frac_midplane"], lc, row["frac_surface"],
               row["theory_surface_number_fraction"], row["lambda_c_co_0.1keV"],
               row["lambda_c_counter_0.1keV"], row["lambda_c_co_1keV"],
               row["lambda_c_counter_1keV"], row["lambda_c_co_10keV"],
               row["lambda_c_counter_10keV"], lc, row["undecided_midplane"],
               row["undecided_surface"]))

    # summary statistics
    fm = np.array([r_["frac_midplane"] for r_ in rows])
    fme = np.array([r_["frac_midplane_err"] for r_ in rows])
    tm = np.array([r_["theory_midplane"] for r_ in rows])
    fs = np.array([r_["frac_surface"] for r_ in rows])
    fse = np.array([r_["frac_surface_err"] for r_ in rows])
    ts = np.array([r_["theory_surface_number_fraction"] for r_ in rows])
    t146 = np.array([r_["theory_simple_1p46"] for r_ in rows])
    eps_a = np.array(eps_list)
    summary = dict(
        midplane_vs_sqrt2eps_max_abs_diff=float(np.max(np.abs(fm - tm))),
        midplane_vs_sqrt2eps_max_sigma=float(np.max(np.abs(fm - tm) / fme)),
        midplane_vs_sqrt2eps_chi2_per_point=float(np.mean(((fm - tm) / fme) ** 2)),
        surface_vs_number_integral_max_abs_diff=float(np.max(np.abs(fs - ts))),
        surface_vs_number_integral_max_sigma=float(np.max(np.abs(fs - ts) / fse)),
        midplane_over_1p46sqrt_eps=(fm / t146).tolist(),
        surface_over_1p46sqrt_eps=(fs / t146).tolist(),
        fit_midplane_coeff_of_sqrt_eps=float(np.sum(fm * np.sqrt(eps_a)) / np.sum(eps_a)),
        fit_surface_coeff_of_sqrt_eps=float(np.sum(fs * np.sqrt(eps_a)) / np.sum(eps_a)),
        lambda_c_0p1keV_max_rel_err=float(np.max([max(abs(r_["lambda_c_co_0.1keV"] / r_["lambda_c_theory"] - 1),
                                                       abs(r_["lambda_c_counter_0.1keV"] / r_["lambda_c_theory"] - 1))
                                                   for r_ in rows])),
        lambda_c_1keV_max_rel_err=float(np.max([max(abs(r_["lambda_c_co_1keV"] / r_["lambda_c_theory"] - 1),
                                                    abs(r_["lambda_c_counter_1keV"] / r_["lambda_c_theory"] - 1))
                                                for r_ in rows])),
        lambda_c_10keV_max_rel_err=float(np.max([max(abs(r_["lambda_c_co_10keV"] / r_["lambda_c_theory"] - 1),
                                                     abs(r_["lambda_c_counter_10keV"] / r_["lambda_c_theory"] - 1))
                                                 for r_ in rows])))

    # ---- full-orbit cross-check at one eps (same initial guiding centres)
    eps_fo = 0.16
    r = eps_fo * tok.R0
    q = float(tok.q_of_r(r))
    Nfo = 200 if quick else 400
    EkeV = 1.0
    v = ob.speed_from_energy(EkeV * ob.KEV, m)
    lam = rng.uniform(-1, 1, Nfo)
    tau_fast = 2 * np.pi * q * tok.R0 / v
    t_max = 3.0 * tau_fast / np.sqrt(eps_fo / 2)
    cls_gc = ob.classify_gc(tok, r, np.zeros(Nfo), lam, EkeV * ob.KEV, m, Q, t_max, tau_fast / 200)
    R = tok.R0 + r
    B = float(tok.Bmag(R, 0.0))
    Xgc = np.tile([R, 0.0, 0.0], (Nfo, 1))
    x0, v0 = ob.fo_from_gc(tok, Xgc, lam * v, v * np.sqrt(1 - lam ** 2),
                           rng.uniform(0, 2 * np.pi, Nfo), m, Q)
    Tg = 2 * np.pi / ob.gyro_frequency(Q, B, m)
    dt = Tg / 20
    st = dict(th=np.zeros(Nfo), dth=np.zeros(Nfo), first=True)

    def on_save(t, xh, vh):
        G = ob.guiding_center_from_fo(tok, xh, vh, m, Q)
        Rg = np.hypot(G[:, 0], G[:, 1])
        th = np.arctan2(G[:, 2], Rg - tok.R0)
        if st["first"]:
            st["th"], st["first"] = th, False
            return
        d = (th - st["th"] + np.pi) % (2 * np.pi) - np.pi
        st["dth"] += d
        st["th"] = th

    t0 = time.time()
    ob.boris_push(tok, x0, v0, m, Q, dt, int(t_max / dt), save_every=10, on_save=on_save)
    wall_fo = time.time() - t0
    cls_fo = np.where(np.abs(st["dth"]) >= 2 * np.pi, 0, 1)
    dec = cls_gc >= 0
    agree = float(np.mean(cls_fo[dec] == cls_gc[dec]))
    lc = float(ob.trapped_boundary_midplane(eps_fo))
    dis = np.where(dec & (cls_fo != cls_gc))[0]
    fo_check = dict(eps=eps_fo, E_keV=EkeV, N=Nfo, steps_per_gyro=20,
                    frac_fo=float(np.mean(cls_fo == 1)),
                    frac_gc=float(np.mean(cls_gc[dec] == 1)),
                    frac_theory=lc, agreement=agree, n_disagree=int(len(dis)),
                    disagree_abs_pitch=np.abs(lam[dis]).tolist(),
                    wall_fo_s=wall_fo)
    print("  FO check eps %.2f: FO %.4f GC %.4f theory %.4f, agreement %.4f" %
          (eps_fo, fo_check["frac_fo"], fo_check["frac_gc"], lc, agree))
    save_results("trapped_fraction", dict(species="deuteron", E_keV_main=E_main, rows=rows,
                                          summary=summary, full_orbit_check=fo_check))

    # ---- figure
    fig, ax = plt.subplots(1, 2, figsize=(12, 5.0))
    a = ax[0]
    ef = np.linspace(0.005, 0.30, 200)
    a.plot(ef, ob.trapped_boundary_midplane(ef), color=C1, lw=1.6,
           label=r"$\sqrt{2\epsilon/(1+\epsilon)}$ (launch at outboard midplane)")
    a.plot(ef, [ob.trapped_number_fraction_surface(e) for e in ef], color=C2, lw=1.6,
           label="surface-averaged number fraction (exact integral)")
    a.plot(ef, ob.trapped_fraction_simple(ef), color=INK2, lw=1.4, ls="--",
           label=r"$f_t \approx 1.46\sqrt{\epsilon}$ (neoclassical effective)")
    a.errorbar(eps_a, fm, yerr=fme, fmt="o", color=C1, ms=6, capsize=2,
               label="simulated: midplane launch")
    a.errorbar(eps_a, fs, yerr=fse, fmt="s", color=C2, ms=6, capsize=2,
               label="simulated: launch spread over the surface")
    if fo_check:
        a.errorbar([eps_fo], [fo_check["frac_fo"]],
                   yerr=[np.sqrt(fo_check["frac_fo"] * (1 - fo_check["frac_fo"]) / Nfo)],
                   fmt="D", mfc="white", mec=INK, ecolor=INK, ms=8, mew=1.4, capsize=2,
                   label="full-orbit check, 1 keV, midplane (%d particles)" % Nfo)
    a.set_xlabel(r"inverse aspect ratio $\epsilon = r/R_0$")
    a.set_ylabel("trapped fraction")
    a.set_title("(a) trapped fraction, 0.1 keV deuterons, isotropic pitch")
    a.legend(fontsize=7.8, loc="upper left")
    a.set_xlim(0, 0.30)
    a.set_ylim(0, 0.85)
    a = ax[1]
    for EkeV_, mk, col in ((0.1, "^", C3), (1.0, "o", C1), (10.0, "s", C2)):
        tag = "%gkeV" % EkeV_
        a.plot(eps_a, [r_["lambda_c_co_" + tag] / r_["lambda_c_theory"] for r_ in rows],
               mk + "-", color=col, ms=6, label=r"%g keV, $v_\parallel > 0$" % EkeV_)
        a.plot(eps_a, [r_["lambda_c_counter_" + tag] / r_["lambda_c_theory"] for r_ in rows],
               mk + "--", color=col, ms=6, mfc="white", label=r"%g keV, $v_\parallel < 0$" % EkeV_)
    a.axhline(1.0, color=INK2, lw=1.0)
    a.set_xlabel(r"inverse aspect ratio $\epsilon$")
    a.set_ylabel(r"measured critical pitch / $\sqrt{2\epsilon/(1+\epsilon)}$")
    a.set_title("(b) trapped-passing boundary at the midplane")
    a.legend(fontsize=8, loc="best")
    fig.tight_layout()
    save_fig(fig, "trapped_fraction.png")

# ================================================================== 5. FO vs GC
def run_benchmark():
    print("[5] full orbit vs guiding center: accuracy and speed")
    tok = MEDIUM
    r0, E_keV = 0.25, 10.0
    quick = "--quick" in sys.argv
    N = 40 if quick else 100
    rng = np.random.default_rng(7)
    lam = np.sort(rng.uniform(0.05, 0.45, N))
    m, Q, v, R, B, vpar, vperp, mu = orbit_setup(tok, E_keV, r0, lam)
    taus = np.array([ob.bounce_period_zow(tok, r0, v, mi, m) for mi in mu])
    T = 2.3 * taus.max()
    Tg = 2 * np.pi / ob.gyro_frequency(Q, B, m)
    dt_fo = Tg / 40
    Xgc = np.tile([R, 0.0, 0.0], (N, 1))
    x0, v0 = ob.fo_from_gc(tok, Xgc, vpar, vperp, rng.uniform(0, 2 * np.pi, N), m, Q)
    t0 = time.time()
    o = ob.boris_push(tok, x0, v0, m, Q, dt_fo, int(T / dt_fo), save_every=8)
    wall_fo = time.time() - t0
    G = ob.guiding_center_from_fo(tok, o["x"], o["v"], m, Q)
    Rg, _, Zg = ob.cart_to_cyl(G)
    runs = {}
    for nper_b in (400, 4000):
        dt_gc = taus.min() / nper_b
        t0 = time.time()
        g = ob.gc_push(tok, np.full(N, R), np.zeros(N), np.zeros(N), vpar, mu, m, Q,
                       dt_gc, int(T / dt_gc))
        runs[nper_b] = (g, time.time() - t0, dt_gc)
    g, wall_gc, dt_gc = runs[400]
    tf, wf, tg, wg, tg2 = [], [], [], [], []
    for j in range(N):
        bf = ob.banana_metrics(o["t"], Rg[:, j], Zg[:, j], tok.R0)
        bg = ob.banana_metrics(g["t"], g["R"][:, j], g["Z"][:, j], tok.R0)
        g2 = runs[4000][0]
        bg2 = ob.banana_metrics(g2["t"], g2["R"][:, j], g2["Z"][:, j], tok.R0)
        tf.append(bf["tau_b"]); wf.append(bf["width"])
        tg.append(bg["tau_b"]); wg.append(bg["width"]); tg2.append(bg2["tau_b"])
    tf, wf, tg, wg, tg2 = map(np.array, (tf, wf, tg, wg, tg2))
    dtau = tg / tf - 1
    dw = wg / wf - 1
    res = dict(N=N, E_keV=E_keV, r0=r0, pitch_range=[0.05, 0.45], T_sim_s=T,
               fo_steps_per_gyro=40, fo_dt_s=dt_fo, fo_steps=int(T / dt_fo),
               gc_dt_s=dt_gc, gc_steps=int(T / dt_gc), gc_steps_per_shortest_bounce=400,
               wall_fo_s=wall_fo, wall_gc_s=wall_gc, speedup=wall_fo / wall_gc,
               step_ratio=int(T / dt_fo) / int(T / dt_gc),
               tau_b_gc_vs_fo_mean_abs_rel=float(np.nanmean(np.abs(dtau))),
               tau_b_gc_vs_fo_max_abs_rel=float(np.nanmax(np.abs(dtau))),
               width_gc_vs_fo_mean_abs_rel=float(np.nanmean(np.abs(dw))),
               width_gc_vs_fo_max_abs_rel=float(np.nanmax(np.abs(dw))),
               width_gc_minus_fo_mean_abs_m=float(np.nanmean(np.abs(wg - wf))),
               gc_dt_convergence_tau_max_abs_rel=float(np.nanmax(np.abs(tg / tg2 - 1))),
               wall_gc_fine_s=runs[4000][1])
    save_results("fo_vs_gc", res)
    print("  speedup %.1f, tau diff mean %.2e max %.2e, width diff mean %.2e max %.2e" %
          (res["speedup"], res["tau_b_gc_vs_fo_mean_abs_rel"], res["tau_b_gc_vs_fo_max_abs_rel"],
           res["width_gc_vs_fo_mean_abs_rel"], res["width_gc_vs_fo_max_abs_rel"]))

    # ---- figure
    c = np.load(os.path.join(HERE, "_dev", "orbit_cache.npz"))
    tau = float(c["tau"])
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.9), gridspec_kw=dict(width_ratios=[0.8, 1.2, 1.1]))
    a = ax[0]
    sel = c["t_fo"] < 1.02 * tau
    xp = c["xp"]
    Rp = np.hypot(xp[sel, 0, 0], xp[sel, 0, 1])
    a.plot(Rp, xp[sel, 0, 2], color="#f9c3a5", lw=0.5, label="full orbit (particle)")
    a.plot(c["Rg"][sel, 0], c["Zg"][sel, 0], color=C2, lw=2.2, label="full orbit, guiding center")
    sg = c["t_gc"] < 1.02 * tau
    a.plot(c["Rgc"][sg, 0], c["Zgc"][sg, 0], color=C1, lw=1.3, ls="--",
           label="guiding-center pusher")
    a.set_aspect("equal")
    a.set_xlabel("R (m)")
    a.set_ylabel("Z (m)")
    a.set_xlim(1.62, 2.02)
    a.set_title("(a) one banana, 10 keV D")
    a.legend(fontsize=7.5, loc="center left")
    a = ax[1]
    tfo = c["t_fo"] / tau
    tgc = c["t_gc"] / tau
    k1 = tfo > 8
    k2 = tgc > 8
    a.plot(tfo[k1], c["Zg"][k1, 0], color=C2, lw=2.2, label="full orbit, guiding center")
    a.plot(tgc[k2], c["Zgc"][k2, 0], color=C1, lw=1.3, ls="--", label="guiding-center pusher")
    a.set_xlabel(r"time / bounce period $\tau_b$")
    a.set_ylabel("Z (m)")
    a.set_title("(b) still in phase after 8 to 10 bounces")
    a.legend(fontsize=8, loc="lower left")
    a = ax[2]
    a.plot(lam, 100 * dtau, "o", color=C1, ms=5, label="bounce period")
    a.plot(lam, 100 * dw, "s", color=C2, ms=5, label="banana width")
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xlabel(r"launch pitch $v_\parallel / v$ (100 trapped deuterons)")
    a.set_ylabel("guiding center vs full orbit (%)")
    a.set_title("(c) ensemble agreement and cost")
    a.legend(fontsize=8, loc="upper left")
    a.text(0.98, 0.04, "full orbit: %d steps, %.1f s\nguiding center: %d steps, %.2f s\n"
           "speed-up %.0fx (same particles, same time span)" %
           (res["fo_steps"], wall_fo, res["gc_steps"], wall_gc, res["speedup"]),
           transform=a.transAxes, ha="right", va="bottom", fontsize=8, color=INK2)
    fig.tight_layout()
    save_fig(fig, "fo_vs_gc.png")


SECTIONS = {"gyration": run_gyration, "orbits": run_orbits, "trapped": run_trapped,
            "benchmark": run_benchmark}

if __name__ == "__main__":
    style()
    names = [a for a in sys.argv[1:] if not a.startswith("-")] or list(SECTIONS)
    for nm in names:
        t0 = time.time()
        SECTIONS[nm]()
        print("  section %s took %.1f s" % (nm, time.time() - t0))
