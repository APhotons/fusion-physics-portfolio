"""
run_all.py : reproduces every figure and number of Module 2.

    python3 run_all.py            # full run (a few minutes)
    python3 run_all.py --quick    # coarser grids, for a fast smoke test

Outputs (in the same folder): solovev_validation.png, convergence.png,
iter_like_equilibrium.png, shaping_scan.png, negative_triangularity.png,
results.json
"""
import json
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from gs_solver import (MU0, CerfonFreidberg, LevelSetBoundary, MillerBoundary, GSOperator,
                       SolovevPsi, SplinePsi, Equilibrium, PolyProfiles, extend_psi,
                       quad_axis, solve_equilibrium, diagnostics, q95_engineering)

QUICK = "--quick" in sys.argv

# ---------------------------------------------------------------------------
# Plot style: opaque white background and dark text so the PNGs read the same
# on light and dark pages. Colour-blind-safe categorical order.
# ---------------------------------------------------------------------------
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.grid": True, "grid.color": "#e3e3e3",
    "grid.linewidth": 0.6, "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "legend.frameon": False, "savefig.dpi": 150,
})
LEVELS = np.linspace(0.1, 0.9, 9)

# ---------------------------------------------------------------------------
# Base-case machine parameters (ITER-like, stated approximations)
# ---------------------------------------------------------------------------
R0, A_MINOR, B0, IP = 6.2, 2.0, 5.3, 15.0e6
KAPPA0, DELTA0, BETAP = 1.7, 0.33, 0.65
# p'(psiN) ~ (1 - psiN), FF'(psiN) ~ (1 - psiN^2): chosen so li(3) and q0 are ITER-like
PROFILES = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
N_MAIN = 129 if QUICK else 257       # grid points in R for the base case
N_SCAN = 97 if QUICK else 129        # grid points in R for the shaping scans

results = {"settings": dict(R0_m=R0, a_m=A_MINOR, B0_T=B0, Ip_MA=IP / 1e6, kappa=KAPPA0,
                            delta=DELTA0, betap_target=BETAP,
                            pprime_profile="(1 - psiN)", ffprime_profile="(1 - psiN^2)",
                            nR_main=N_MAIN, nR_scan=N_SCAN)}
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:6.1f} s] {msg}", flush=True)


def fnum(x):
    return float(np.round(float(x), 6))


# ===========================================================================
# 1. Solov'ev validation (Cerfon and Freidberg 2010, ITER-like parameters)
# ===========================================================================
log("Solov'ev validation")
EPS_S, KAP_S, DEL_S, A_S = 0.32, 1.7, 0.33, -0.155
cf = CerfonFreidberg(EPS_S, KAP_S, DEL_S, A_S)
bb = (R0 * (1 - EPS_S), R0 * (1 + EPS_S), -R0 * KAP_S * EPS_S, R0 * KAP_S * EPS_S)
sol_b = LevelSetBoundary(lambda R, Z: cf.Psi(R / R0, Z / R0), bb, (R0, 0.0))

# psi0 sets the overall scale; pick it so the Solov'ev plasma also carries 15 MA
op_ref = GSOperator(sol_b, 257)
shape_src = lambda R: (1 - A_S) * (R / R0) ** 2 + A_S
m = op_ref.wmask
PSI0 = -IP * MU0 * R0 ** 2 / np.sum(op_ref.w[m] * shape_src(op_ref.grid.RR[m]) / op_ref.grid.RR[m])
an = SolovevPsi(cf, R0, PSI0)
# analytic magnetic axis (on the midplane by symmetry)
xs = np.linspace(R0 * 0.95, R0 * 1.15, 200001)
i_ax = np.argmax(an(xs, 0 * xs))
PSI_AX_AN, R_AX_AN = float(an(xs[i_ax], 0.0)), float(xs[i_ax])

pprime_S = -(1 - A_S) * PSI0 / (MU0 * R0 ** 4)
ffprime_S = -A_S * PSI0 / R0 ** 2
Fb_S = R0 * B0


def solovev_funcs(psi_ax):
    p = lambda x: pprime_S * psi_ax * (1 - np.asarray(x))
    F = lambda x: np.sqrt(Fb_S ** 2 + 2 * ffprime_S * psi_ax * (1 - np.asarray(x)))
    J = lambda R, x: -(PSI0 / (MU0 * R0 ** 2 * R)) * shape_src(R) + 0 * x
    return p, F, J


conv_N = [33, 49, 65, 97, 129, 193, 257] if QUICK else [33, 49, 65, 97, 129, 193, 257, 385, 513]
conv = []
for nR in conv_N:
    t = time.time()
    op = GSOperator(sol_b, nR)
    psi = op.solve(PSI0 / R0 ** 2 * shape_src(op.Rin))
    exact = an(op.grid.RR, op.grid.ZZ)
    err = (psi - exact)[op.inside] / abs(PSI_AX_AN)
    across = int(round(2 * R0 * EPS_S / op.grid.hR))
    conv.append(dict(nR=nR, nZ=op.grid.nZ, unknowns=op.n, h_m=op.grid.hR, points_across=across,
                     max_rel_err=float(np.abs(err).max()), rms_rel_err=float(np.sqrt(np.mean(err ** 2))),
                     seconds=time.time() - t))
    log(f"  nR={nR:4d}  unknowns={op.n:7d}  max={conv[-1]['max_rel_err']:.3e}  rms={conv[-1]['rms_rel_err']:.3e}")

h = np.array([c["h_m"] for c in conv])
emax = np.array([c["max_rel_err"] for c in conv])
erms = np.array([c["rms_rel_err"] for c in conv])
fit = lambda e, sel: float(np.polyfit(np.log(h[sel]), np.log(e[sel]), 1)[0])
fine = slice(3, None)          # fit on the finer grids (asymptotic range)
order_max, order_rms = fit(emax, fine), fit(erms, fine)
pair_orders = [float(np.log(erms[i] / erms[i + 1]) / np.log(h[i] / h[i + 1])) for i in range(len(h) - 1)]

# detailed comparison at the figure resolution
NV = 129
op_v = GSOperator(sol_b, NV)
psi_v = op_v.solve(PSI0 / R0 ** 2 * shape_src(op_v.Rin))
psi_v_full = extend_psi(op_v, psi_v)
pax_v, _, _ = quad_axis(psi_v, op_v.inside, op_v.grid.R, op_v.grid.Z)
pf, Ff, Jf = solovev_funcs(pax_v)
eq_num = Equilibrium(op_v, psi_v_full, SplinePsi(op_v.grid.R, op_v.grid.Z, psi_v_full), pax_v,
                     pf, Ff, Jf, IP, B0, R0, R0 * EPS_S)
eq_num.psi_axis = eq_num.psi_axis_interp
pf, Ff, Jf = solovev_funcs(PSI_AX_AN)
exact_v = an(op_v.grid.RR, op_v.grid.ZZ)
eq_an = Equilibrium(op_v, exact_v, an, PSI_AX_AN, pf, Ff, Jf, IP, B0, R0, R0 * EPS_S)
eq_an.psi_axis = eq_an.psi_axis_interp
xq = np.linspace(0.02, 1.0, 50)
q_num, q_an = eq_num.q_profile(xq), eq_an.q_profile(xq)
q_rel = np.abs(q_num - q_an) / q_an
# analytic q on axis from the exact Hessian (independent check of the tracing)
Hxx = an(R_AX_AN, 0.0, 2, 0)
Hzz = an(R_AX_AN, 0.0, 0, 2)
q0_exact = float(Ff(0.0) / (R_AX_AN * np.sqrt(Hxx * Hzz)))
q_trace_near_axis = float(eq_an.q_profile([1e-4])[0])
glob_num = eq_num.globals()
err_v = (psi_v - exact_v)[op_v.inside] / abs(PSI_AX_AN)

results["solovev_validation"] = dict(
    reference="Cerfon and Freidberg, Phys. Plasmas 17, 032502 (2010), up-down symmetric ITER-like case",
    eps=EPS_S, kappa=KAP_S, delta=DEL_S, A=A_S, R0_m=R0, psi0=PSI0,
    error_definition="|psi_num - psi_exact| / |psi_exact at axis| over all interior grid nodes",
    grids=conv, observed_order_max=order_max, observed_order_rms=order_rms,
    pairwise_order_rms=pair_orders,
    figure_grid=dict(nR=NV, h_m=op_v.grid.hR, max_rel_err=float(np.abs(err_v).max()),
                     rms_rel_err=float(np.sqrt(np.mean(err_v ** 2))),
                     axis_R_num_m=eq_num.R_axis, axis_R_exact_m=R_AX_AN,
                     axis_R_err_m=eq_num.R_axis - R_AX_AN,
                     psi_axis_rel_err=(eq_num.psi_axis_interp - PSI_AX_AN) / PSI_AX_AN,
                     q_max_rel_diff_num_vs_exact=float(q_rel.max()),
                     q0_num=eq_num.q_axis(), q0_exact=q0_exact,
                     q_traced_at_psiN_1em4_exact_field=q_trace_near_axis,
                     q95_num=float(eq_num.q_profile([0.95])[0]), q95_exact=float(eq_an.q_profile([0.95])[0]),
                     ampere_rel_err=float((glob_num["Ip_ampere_A"] - IP) / IP)))
log(f"  order(max)={order_max:.2f} order(rms)={order_rms:.2f}  q max rel diff={q_rel.max():.2e}")

# ---- figure: solovev_validation.png ------------------------------------------
g = op_v.grid
fig = plt.figure(figsize=(13, 5.2))
gs = GridSpec(1, 3, width_ratios=[1, 1.15, 1.25], wspace=0.35)
ax = fig.add_subplot(gs[0])
psin_num = 1 - psi_v_full / eq_num.psi_axis
psin_an = 1 - exact_v / PSI_AX_AN
Rb, Zb = sol_b.curve(1024)
ax.plot(np.r_[Rb, Rb[0]], np.r_[Zb, Zb[0]], color=INK, lw=1.6)
ax.contour(g.R, g.Z, psin_an.T, LEVELS, colors=C2, linewidths=2.6, linestyles="-")
ax.contour(g.R, g.Z, psin_num.T, LEVELS, colors=C1, linewidths=1.0, linestyles="--")
ax.plot([R_AX_AN], [0], "o", color=C2, ms=9)
ax.plot([eq_num.R_axis], [eq_num.Z_axis], "x", color=C1, ms=8, mew=2)
ax.plot([], [], color=C2, lw=2.6, label="analytic (Cerfon-Freidberg)")
ax.plot([], [], color=C1, lw=1.0, ls="--", label=f"numerical, {NV} x {g.nZ} grid")
ax.set_aspect("equal")
ax.set_xlabel("R (m)")
ax.set_ylabel("Z (m)")
ax.set_title("Flux surfaces, psiN = 0.1 ... 0.9")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.32), fontsize=8.5)
ax.grid(False)

ax = fig.add_subplot(gs[1])
errmap = np.full(g.RR.shape, np.nan)
errmap[op_v.inside] = np.abs(err_v)
im = ax.pcolormesh(g.R, g.Z, (errmap * 1e6).T, cmap="Blues", shading="nearest")
ax.plot(np.r_[Rb, Rb[0]], np.r_[Zb, Zb[0]], color=INK, lw=1.2)
cb = fig.colorbar(im, ax=ax, shrink=0.85)
cb.set_label("|psi_num - psi_exact| / |psi_axis|  (x 1e-6)")
ax.set_aspect("equal")
ax.set_xlabel("R (m)")
ax.set_ylabel("Z (m)")
ax.set_title(f"Pointwise error, max {np.abs(err_v).max():.1e}")
ax.grid(False)

ax = fig.add_subplot(gs[2])
ax.plot(xq, q_an, color=C2, lw=3.0, label="q from exact psi")
ax.plot(xq, q_num, color=C1, lw=1.4, ls="--", label="q from numerical psi")
ax.plot([0], [q0_exact], "o", color=C2, ms=8, label=f"exact on-axis q0 = {q0_exact:.4f}")
ax.set_xlabel("normalised poloidal flux psiN")
ax.set_ylabel("safety factor q")
ax.set_title(f"q profile, max rel. difference {q_rel.max():.1e}")
ax.legend(fontsize=8.5, loc="upper left")
ax.set_xlim(0, 1.02)
fig.suptitle("Validation against the Solov'ev analytic equilibrium (ITER-like shape, constant p' and FF')",
             fontsize=12, fontweight="bold")
fig.savefig("solovev_validation.png", bbox_inches="tight")
plt.close(fig)

# ---- figure: convergence.png -------------------------------------------------
fig, ax = plt.subplots(figsize=(6.4, 4.8))
ax.loglog(h * 100, emax, "o-", color=C1, ms=7, label=f"max error (fitted order {order_max:.2f})")
ax.loglog(h * 100, erms, "s-", color=C2, ms=7, label=f"RMS error (fitted order {order_rms:.2f})")
href = np.array([h[3], h[-1]])
ax.loglog(href * 100, erms[3] * (href / h[3]) ** 2, color=INK2, lw=1.2, ls=":", label="slope 2 reference")
for c in conv:
    ax.annotate(f"{c['points_across']}", (c["h_m"] * 100, c["max_rel_err"]), textcoords="offset points",
                xytext=(0, 8), ha="center", fontsize=7.5, color=INK2)
ax.set_xlabel("grid spacing h (cm)")
ax.set_ylabel("error in psi relative to |psi_axis|")
ax.set_title("Grid convergence vs the Solov'ev solution")
ax.text(0.98, 0.03, "labels: grid points across the plasma width", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=8, color=INK2)
ax.legend(fontsize=8.5, loc="upper left")
ax.grid(True, which="both", color="#ececec")
fig.savefig("convergence.png", bbox_inches="tight")
plt.close(fig)
log("  saved solovev_validation.png, convergence.png")
with open("results.json", "w") as f:
    json.dump(results, f, indent=2)

# ===========================================================================
# 2. ITER-like base case + resolution study
# ===========================================================================
log("ITER-like base case")
base_b = MillerBoundary(R0, A_MINOR, KAPPA0, DELTA0)
res_N = [65, 97, 129, 193] if QUICK else [97, 129, 193, 257, 385]
res_study = []
eq_base = None
for nR in res_N:
    eq = solve_equilibrium(base_b, nR, IP, BETAP, B0, PROFILES, R0=R0, a=A_MINOR)
    d, xq_b, q_b = diagnostics(eq)
    res_study.append(dict(nR=nR, h_m=eq.g.hR, iterations=eq.meta["iterations"],
                          **{k: d[k] for k in ("q0", "q95", "q_edge", "li3", "betat", "shafranov_shift_m",
                                                "kappa95", "delta95", "ampere_rel_err")}))
    log(f"  nR={nR}: q0={d['q0']:.4f} q95={d['q95']:.4f} qedge={d['q_edge']:.4f} li3={d['li3']:.4f}"
        f" shift={d['shafranov_shift_m']:.4f} its={eq.meta['iterations']}")
    if nR == N_MAIN:
        eq_base, d_base, xq_base, q_base = eq, d, xq_b, q_b
ref = res_study[-1]
numerr = {k: max(abs(r[k] - ref[k]) for r in res_study if r["nR"] >= N_MAIN)
          for k in ("q0", "q95", "q_edge", "li3", "shafranov_shift_m")}
eng_b = q95_engineering(A_MINOR, R0, B0, IP / 1e6, KAPPA0, DELTA0)
eng_95 = q95_engineering(A_MINOR, R0, B0, IP / 1e6, d_base["kappa95"], d_base["delta95"])
results["iter_like"] = dict(
    diagnostics={k: (fnum(v) if np.isscalar(v) else v) for k, v in d_base.items()},
    picard_iterations=eq_base.meta["iterations"], picard_final_change=eq_base.meta["final_change"],
    q95_engineering_boundary_shape=eng_b, q95_engineering_95_shape=eng_95,
    q95_sim_over_eng_boundary=d_base["q95"] / eng_b, q95_sim_over_eng_95=d_base["q95"] / eng_95,
    resolution_study=res_study, numerical_uncertainty_vs_finest=numerr,
    q_profile=dict(psiN=[fnum(v) for v in xq_base], q=[fnum(v) for v in q_base]))

# ---- figure: iter_like_equilibrium.png --------------------------------------
eq, g = eq_base, eq_base.g
psin = 1 - eq.psi_full / eq.psi_axis
fig = plt.figure(figsize=(11.5, 7.6))
gs = GridSpec(3, 2, width_ratios=[1.0, 1.25], hspace=0.55, wspace=0.28)
ax = fig.add_subplot(gs[:, 0])
Rb, Zb = base_b.curve_param(1024)
cs = ax.contour(g.R, g.Z, psin.T, LEVELS, cmap="Blues_r", vmin=-0.3, vmax=1.2, linewidths=1.3)
ax.contour(g.R, g.Z, psin.T, [0.95], colors=C2, linewidths=1.6, linestyles="--")
ax.plot(np.r_[Rb, Rb[0]], np.r_[Zb, Zb[0]], color=INK, lw=2)
ax.plot([eq.R_axis], [eq.Z_axis], "o", color=C2, ms=7)
ax.plot([R0], [0], "+", color=INK, ms=10, mew=1.6)
ax.annotate(f"magnetic axis\nR = {eq.R_axis:.3f} m\nshift = {100 * d_base['shafranov_shift_m']:.1f} cm",
            (eq.R_axis, eq.Z_axis), xytext=(eq.R_axis + 0.25, 1.35), fontsize=8.5,
            bbox=dict(fc="white", ec="none", alpha=0.9, pad=1.5),
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.plot([], [], color=C2, ls="--", lw=1.6, label="psiN = 0.95")
ax.plot([], [], color=INK, lw=2, label="prescribed boundary")
ax.plot([], [], "+", color=INK, ms=9, mew=1.6, label="geometric centre R0")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), fontsize=8.5, ncol=2)
ax.set_aspect("equal")
ax.set_xlabel("R (m)")
ax.set_ylabel("Z (m)")
ax.set_title(f"Flux surfaces (psiN = 0.1 ... 0.9)")
ax.grid(False)

ax = fig.add_subplot(gs[0, 1])
ax.plot(xq_base, q_base, color=C1)
ax.plot([0], [d_base["q0"]], "o", color=C1, ms=7, label=f"q0 = {d_base['q0']:.2f} (on axis)")
ax.plot([0.95], [d_base["q95"]], "o", color=C2, ms=8, label=f"q95 = {d_base['q95']:.2f}")
ax.plot([1.0], [d_base["q_edge"]], "s", color=C3, ms=8, label=f"q edge = {d_base['q_edge']:.2f}")
ax.axhline(eng_b, color=INK2, lw=1.2, ls=":", label=f"engineering q95 estimate = {eng_b:.2f}")
ax.legend(loc="upper left", fontsize=8, ncol=2)
ax.set_xlim(0, 1.03)
ax.set_ylim(0, max(q_base) * 1.45)
ax.set_xlabel("psiN")
ax.set_ylabel("q")
ax.set_title("Safety factor (field-line integral on each surface)")

ax = fig.add_subplot(gs[1, 1])
xp = np.linspace(0, 1, 200)
ax.plot(xp, eq.p_func(xp) / 1e3, color=C2)
ax.set_xlabel("psiN")
ax.set_ylabel("p (kPa)")
ax.set_title(f"Pressure, betap = {d_base['betap']:.2f}, beta_t = {100 * d_base['betat']:.2f}%")
ax.set_xlim(0, 1.03)

ax = fig.add_subplot(gs[2, 1])
Rm = np.linspace(R0 - A_MINOR, R0 + A_MINOR, 400)
xm = np.clip(eq.psiN(Rm, 0 * Rm), 0, 1)
ax.plot(Rm, eq.J_func(Rm, xm) / 1e6, color=C3)
ax.axvline(eq.R_axis, color=INK2, lw=0.8, ls=":")
ax.set_xlabel("R on the midplane (m)")
ax.set_ylabel("J_phi (MA/m^2)")
ax.set_title(f"Toroidal current density, Ip = {IP / 1e6:.0f} MA, li(3) = {d_base['li3']:.2f}")
fig.suptitle(f"ITER-like fixed-boundary equilibrium: R0 = {R0} m, a = {A_MINOR} m, B0 = {B0} T, "
             f"kappa = {KAPPA0}, delta = {DELTA0}", fontsize=12, fontweight="bold")
fig.savefig("iter_like_equilibrium.png", bbox_inches="tight")
plt.close(fig)
log("  saved iter_like_equilibrium.png")
with open("results.json", "w") as f:
    json.dump(results, f, indent=2)

# ===========================================================================
# 3. Shaping scans at fixed Ip, B0, betap, profiles
# ===========================================================================
log("shaping scans")
keys = ("q0", "q95", "q_edge", "li3", "betat", "betaN", "shafranov_shift_m", "shift_from_centroid_m",
        "R_centroid_m", "kappa95", "delta95", "perimeter_m", "area_m2", "volume_m3")


def run_scan(kappas, deltas):
    rows = []
    for k, dl in zip(kappas, deltas):
        b = MillerBoundary(R0, A_MINOR, k, dl)
        eq = solve_equilibrium(b, N_SCAN, IP, BETAP, B0, PROFILES, R0=R0, a=A_MINOR)
        d, _, _ = diagnostics(eq)
        row = dict(kappa=float(k), delta=float(dl), iterations=eq.meta["iterations"],
                   **{kk: float(d[kk]) for kk in keys})
        row["q95_eng_boundary"] = q95_engineering(A_MINOR, R0, B0, IP / 1e6, k, dl)
        row["q95_eng_95"] = q95_engineering(A_MINOR, R0, B0, IP / 1e6, d["kappa95"], d["delta95"])
        rows.append(row)
        log(f"  kappa={k:.2f} delta={dl:+.2f}: q95={d['q95']:.3f} qedge={d['q_edge']:.3f} "
            f"eng={row['q95_eng_boundary']:.3f} eng95={row['q95_eng_95']:.3f} its={eq.meta['iterations']}")
    return rows


kap_list = np.round(np.linspace(1.0, 2.0, 11), 3)
del_list = np.round(np.linspace(-0.4, 0.6, 11), 3)
scan_k = run_scan(kap_list, [DELTA0] * len(kap_list))
scan_d = run_scan([KAPPA0] * len(del_list), del_list)


def agreement(rows, key):
    r = np.array([row["q95"] / row[key] for row in rows])
    return dict(mean_ratio=float(r.mean()), min_ratio=float(r.min()), max_ratio=float(r.max()),
                mean_abs_pct_dev=float(100 * np.mean(np.abs(r - 1))),
                max_abs_pct_dev=float(100 * np.max(np.abs(r - 1))))


results["shaping_scan"] = dict(
    fixed=dict(Ip_MA=IP / 1e6, B0_T=B0, betap=BETAP, R0_m=R0, a_m=A_MINOR, nR=N_SCAN),
    q95_engineering_formula="q95 = 5 a^2 B0/(R0 Ip[MA]) * (1 + k^2 (1 + 2 d^2 - 1.2 d^3))/2 * (1.17 - 0.65 eps)/(1 - eps^2)^2 (ITER Physics Basis 1999)",
    kappa_scan=scan_k, delta_scan=scan_d,
    agreement_kappa_scan_vs_boundary_shape=agreement(scan_k, "q95_eng_boundary"),
    agreement_kappa_scan_vs_95_shape=agreement(scan_k, "q95_eng_95"),
    agreement_delta_scan_vs_boundary_shape=agreement(scan_d, "q95_eng_boundary"),
    agreement_delta_scan_vs_95_shape=agreement(scan_d, "q95_eng_95"),
    agreement_delta_ge0_vs_boundary_shape=agreement([r for r in scan_d if r["delta"] >= 0], "q95_eng_boundary"),
    agreement_delta_ge0_vs_95_shape=agreement([r for r in scan_d if r["delta"] >= 0], "q95_eng_95"))

# ---- figure: shaping_scan.png ---------------------------------------------------
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
for ax, rows, xk, xlabel, fixed in ((axs[0], scan_k, "kappa", "elongation kappa (boundary)",
                                     f"delta = {DELTA0}"),
                                    (axs[1], scan_d, "delta", "triangularity delta (boundary)",
                                     f"kappa = {KAPPA0}")):
    xv = [r[xk] for r in rows]
    ax.plot(xv, [r["q_edge"] for r in rows], "s-", color=C3, ms=6, label="q edge (psiN = 1), solver")
    ax.plot(xv, [r["q95"] for r in rows], "o-", color=C1, ms=6, label="q95, solver")
    ax.plot(xv, [r["q95_eng_boundary"] for r in rows], "--", color=C2, lw=2,
            label="engineering q95, boundary kappa and delta")
    ax.plot(xv, [r["q95_eng_95"] for r in rows], ":", color=C4, lw=2.2,
            label="engineering q95, kappa95 and delta95 from solver")
    ax.set_xlabel(xlabel)
    ax.set_title(f"Scan at fixed Ip = 15 MA, {fixed}")
axs[0].set_ylabel("safety factor")
axs[0].legend(fontsize=8.5, loc="upper left")
axs[1].axvspan(-0.45, 0.0, color="#f1f1f1", zorder=0)
axs[1].set_xlim(-0.45, 0.65)
axs[1].text(-0.2, 4.35, "negative delta: outside the\nrange the formula was built for", ha="center",
            fontsize=8.5, color=INK2)
fig.suptitle("Plasma shaping raises q at fixed current (R0 = 6.2 m, a = 2 m, B0 = 5.3 T, betap = 0.65)",
             fontsize=12, fontweight="bold")
fig.savefig("shaping_scan.png", bbox_inches="tight")
plt.close(fig)
log("  saved shaping_scan.png")
with open("results.json", "w") as f:
    json.dump(results, f, indent=2)

# ===========================================================================
# 4. Negative triangularity vs positive triangularity (mirror shapes)
# ===========================================================================
log("negative triangularity")
nt = {}
for dl in (DELTA0, -DELTA0):
    b = MillerBoundary(R0, A_MINOR, KAPPA0, dl)
    eq = eq_base if dl == DELTA0 else solve_equilibrium(b, N_MAIN, IP, BETAP, B0, PROFILES, R0=R0, a=A_MINOR)
    d, xq_n, q_n = (d_base, xq_base, q_base) if dl == DELTA0 else diagnostics(eq)
    nt[dl] = (b, eq, d, xq_n, q_n)
results["negative_triangularity"] = {
    f"delta_{dl:+.2f}": {k: float(nt[dl][2][k]) for k in keys + ("q_edge", "betap", "p0_Pa")}
    for dl in nt}
for dl in nt:
    dd = nt[dl][2]
    rec = results["negative_triangularity"][f"delta_{dl:+.2f}"]
    rec["R_axis_m"] = float(dd["R_axis_m"])
    rec["q95_eng_boundary"] = q95_engineering(A_MINOR, R0, B0, IP / 1e6, KAPPA0, dl)
    rec["q95_eng_95"] = q95_engineering(A_MINOR, R0, B0, IP / 1e6, dd["kappa95"], dd["delta95"])

fig = plt.figure(figsize=(12.5, 6.2))
gs = GridSpec(1, 3, width_ratios=[1, 1, 1.35], wspace=0.3)
for col, dl in enumerate((DELTA0, -DELTA0)):
    b, eq, d, _, _ = nt[dl]
    g = eq.g
    ax = fig.add_subplot(gs[col])
    psin = 1 - eq.psi_full / eq.psi_axis
    ax.contour(g.R, g.Z, psin.T, LEVELS, cmap="Blues_r", vmin=-0.3, vmax=1.2, linewidths=1.2)
    Rb, Zb = b.curve_param(1024)
    ax.plot(np.r_[Rb, Rb[0]], np.r_[Zb, Zb[0]], color=INK, lw=2)
    ax.plot([eq.R_axis], [eq.Z_axis], "o", color=C1 if dl > 0 else C2, ms=7)
    ax.plot([R0], [0], "+", color=INK, ms=10, mew=1.6)
    ax.set_aspect("equal")
    ax.set_xlim(R0 - A_MINOR - 0.3, R0 + A_MINOR + 0.3)
    ax.set_xlabel("R (m)")
    if col == 0:
        ax.set_ylabel("Z (m)")
    ax.set_title(f"delta = {dl:+.2f}")
    ax.plot([d["R_centroid_m"]], [0], "x", color=INK2, ms=7, mew=1.6)
    ax.text(0.5, -0.2, f"q95 = {d['q95']:.2f}\naxis shift from R0: {100 * d['shafranov_shift_m']:.1f} cm\n"
            f"axis shift from area centroid: {100 * d['shift_from_centroid_m']:.1f} cm",
            transform=ax.transAxes, ha="center", va="top", fontsize=8.5)
    ax.grid(False)
fig.text(0.33, 0.97, "markers:  + geometric centre R0,   x area centroid of the boundary,   "
         "filled dot = magnetic axis", ha="center", fontsize=8.5, color=INK2)
ax = fig.add_subplot(gs[2])
for dl, col in ((DELTA0, C1), (-DELTA0, C2)):
    _, _, d, xq_n, q_n = nt[dl]
    ax.plot(xq_n, q_n, color=col, label=f"delta = {dl:+.2f}: q95 = {d['q95']:.2f}, q edge = {d['q_edge']:.2f}")
ax.set_xlabel("psiN")
ax.set_ylabel("q")
ax.set_xlim(0, 1.03)
ax.set_title("Safety factor profiles")
ax.legend(fontsize=8.5, loc="upper left")
fig.suptitle("Negative vs positive triangularity at the same Ip = 15 MA, kappa = 1.7, betap = 0.65",
             fontsize=12, fontweight="bold", y=1.03)
fig.savefig("negative_triangularity.png", bbox_inches="tight")
plt.close(fig)
log("  saved negative_triangularity.png")

# headline numbers derived from the runs above (quoted in writeup.md)
qk = [r["q95"] for r in scan_k]
qd = [r["q95"] for r in scan_d]
pos, neg = nt[DELTA0][2], nt[-DELTA0][2]
results["derived"] = dict(
    q95_ratio_kappa2_over_kappa1=qk[-1] / qk[0],
    q95_range_kappa_scan=[min(qk), max(qk)], q95_range_delta_scan=[min(qd), max(qd)],
    qedge_range_kappa_scan=[min(r["q_edge"] for r in scan_k), max(r["q_edge"] for r in scan_k)],
    qedge_range_delta_scan=[min(r["q_edge"] for r in scan_d), max(r["q_edge"] for r in scan_d)],
    li3_range_kappa_scan=[min(r["li3"] for r in scan_k), max(r["li3"] for r in scan_k)],
    q0_range_kappa_scan=[min(r["q0"] for r in scan_k), max(r["q0"] for r in scan_k)],
    betat_range_kappa_scan=[min(r["betat"] for r in scan_k), max(r["betat"] for r in scan_k)],
    qedge_over_q95_kappa1=scan_k[0]["q_edge"] / scan_k[0]["q95"],
    qedge_over_q95_kappa2=scan_k[-1]["q_edge"] / scan_k[-1]["q95"],
    qedge_over_q95_delta06=scan_d[-1]["q_edge"] / scan_d[-1]["q95"],
    q95_drop_negative_vs_positive_delta_pct=100 * (pos["q95"] - neg["q95"]) / pos["q95"],
    qedge_drop_negative_vs_positive_delta_pct=100 * (pos["q_edge"] - neg["q_edge"]) / pos["q_edge"],
    max_abs_change_257_to_385=max(numerr.values()))
results["reference_values_not_computed"] = dict(
    note="literature values used only for context in the writeup, not outputs of this code",
    ITER_design_q95=3.0, ITER_separatrix_kappa_approx=1.85, ITER_separatrix_delta_approx=0.49,
    ITER_li3_approx=0.85)

results["runtime_s"] = time.time() - T0
with open("results.json", "w") as f:
    json.dump(results, f, indent=2)
log("done; wrote results.json")
