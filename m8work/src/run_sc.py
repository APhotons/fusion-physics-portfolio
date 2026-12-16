"""
run_sc.py : Module 8 follow-up driver (self-consistent bootstrap equilibria).
Usage: python run_sc.py <m2-code-dir> <out-dir>
"""
import sys, os, json, time
import numpy as np

M2, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, M2)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics, MU0  # noqa
import bootstrap as bs  # noqa
import selfconsistent as scm  # noqa

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa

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
T0 = time.time()
R0, A, B0, IP, KAPPA, DELTA = 6.2, 2.0, 5.3, 15e6, 1.7, 0.33
PROF = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
NR, NS = 257, 240
XS = (np.arange(NS) + 0.5) / NS
rho = np.sqrt(XS)


def log(m):
    print(f"[{time.time() - T0:6.1f}s] {m}", flush=True)


def ipdg89(eq, d, betap):
    """ITER Physics Design Guidelines 1989 empirical scaling, as documented in the UKAEA PROCESS
    code: f = C_BS (eps^0.5 beta_pa)^1.3, C_BS = 1.32 - 0.235 r + 0.0185 r^2, r = q95/q0,
    beta_pa = <p> / (B_pa^2/2mu0), B_pa = I[MA]/(5 <a>), <a> = sqrt(V/(2 pi^2 R0))."""
    r = d["q95"] / d["q0"]
    C = 1.32 - 0.235 * r + 0.0185 * r ** 2
    abar = np.sqrt(d["volume_m3"] / (2 * np.pi ** 2 * R0))
    Bpa = (IP / 1e6) / (5 * abar)
    beta_pa = d["p_avg_Pa"] / (Bpa ** 2 / (2 * MU0))
    return dict(C_BS=C, beta_pa=beta_pa, a_bar_m=abar, f_bs=C * (np.sqrt(A / R0) * beta_pa) ** 1.3)


res = {"settings": dict(nR=NR, n_surfaces=NS, outer_relaxation=0.7, tol_fbs=1e-3, tol_stop=1e-6,
                        model="J_phi = a_p R fp + c_F fF/R + FF_bs/(mu0 R); FF_bs = mu0 F <j_bs.B>/<B^2>; "
                              "a_p from betap, c_F from Ip = 15 MA; driven part keeps the Module 2 "
                              "(1 - psiN^2) FF' shape scaled down"),
       "cases": {}}
store = {}
b_ = MillerBoundary(R0, A, KAPPA, DELTA)
for betap in (0.65, 1.3):
    log(f"betap = {betap}: non-self-consistent reference")
    eq0 = solve_equilibrium(b_, NR, IP, betap, B0, PROF, R0=R0, a=A)
    eq0.meta["profiles"] = PROF
    d0, _, _ = diagnostics(eq0)
    sq0 = bs.surface_quantities(eq0, XS)
    b0 = bs.bootstrap_profile(eq0, sq0)
    f0 = float(np.sum(bs.toroidal_current_from_jB(b0["jB_bs"], sq0)) / NS) / IP
    log(f"  ref: q0={d0['q0']:.4f} q95={d0['q95']:.4f} li3={d0['li3']:.4f} f_bs={f0:.5f}")
    log("  self-consistent iteration")
    eq, sq, b, FFbs, hist, n_tol = scm.self_consistent(b_, NR, IP, betap, B0, PROF, R0, A, XS, log=log)
    d, _, _ = diagnostics(eq)
    f1 = hist[-1]["f_bs_computed"]
    jB_tot = scm.jB_total(eq, sq, FFbs)
    jB_bs_in = FFbs(XS) / MU0 * sq["B2avg"] / sq["F"]       # bootstrap <j.B> carried by the solve
    keys = ("q0", "q95", "q_edge", "li3", "li1", "betat", "betaN", "R_axis_m", "shafranov_shift_m",
            "Ip_rel_err", "ampere_rel_err")
    case = dict(
        non_self_consistent={**{k: d0[k] for k in keys}, "f_bs": f0, "IPDG89_estimate": ipdg89(eq0, d0, betap)},
        self_consistent={**{k: d[k] for k in keys}, "f_bs": f1,
                         "f_bs_carried_by_equilibrium": hist[-1]["f_bs_in_equilibrium"],
                         "driven_current_MA": IP * (1 - hist[-1]["f_bs_in_equilibrium"]) / 1e6,
                         "c_F_ratio_to_reference": eq.meta["c_F"] / eq0.meta["c_F"],
                         "IPDG89_estimate": ipdg89(eq, d, betap)},
        change={k: d[k] - d0[k] for k in ("q0", "q95", "q_edge", "li3", "R_axis_m")},
        f_bs_change=f1 - f0,
        outer_iterations_to_df_below_1em3=n_tol,
        outer_iterations_to_mismatch_below_1em3=next((x["outer"] for x in hist if abs(x["f_bs_computed"] - x["f_bs_in_equilibrium"]) < 1e-3), None),
        final_mismatch_f_bs_computed_minus_carried=hist[-1]["f_bs_computed"] - hist[-1]["f_bs_in_equilibrium"], outer_iterations_total=len(hist) - 1,
        history=hist,
        q_at_psiN={str(x): dict(ref=float(np.interp(x, XS, sq0["q"])), sc=float(np.interp(x, XS, sq["q"])))
                   for x in (0.1, 0.25, 0.5, 0.75, 0.9)},
        q_min_sc=float(sq["q"].min()), q_min_psiN_sc=float(XS[np.argmin(sq["q"])]))
    res["cases"][f"betap_{betap}"] = case
    log(f"  SC: q0={d['q0']:.4f} q95={d['q95']:.4f} li3={d['li3']:.4f} f_bs={f1:.5f} "
        f"(df to <1e-3 after {n_tol} outer its; {len(hist) - 1} total)")
    store[betap] = dict(sq0=sq0, b0=b0, sq=sq, b=b, jB_tot=jB_tot, jB_bs_in=jB_bs_in,
                        jB_eq0=b0["jB_eq"], hist=hist, f0=f0, f1=f1, d0=d0, d=d)
    json.dump(res, open(os.path.join(OUT, "results_sc_partial.json"), "w"), indent=1, default=float)

res["runtime_s"] = time.time() - T0
json.dump(res, open(os.path.join(OUT, "results_sc.json"), "w"), indent=1, default=float)

log("Figure")
fig, ax = plt.subplots(1, 3, figsize=(14.5, 4.2))
s = store[0.65]
ax[0].plot(rho, s["jB_eq0"] / B0 / 1e6, color=C1, ls="--", label="total, Module 2 (no bootstrap)")
ax[0].plot(rho, s["jB_tot"] / B0 / 1e6, color=C1, label="total, self-consistent")
ax[0].plot(rho, s["jB_bs_in"] / B0 / 1e6, color=C2, label=f"bootstrap part (f_bs = {s['f1']:.3f})")
ax[0].plot(rho, (s["jB_tot"] - s["jB_bs_in"]) / B0 / 1e6, color=C3, label="driven / ohmic part")
ax[0].set_xlabel(r"$\rho = \sqrt{\psi_N}$"); ax[0].set_ylabel(r"$\langle j\cdot B\rangle/B_0$  (MA/m$^2$)")
ax[0].set_title(r"Parallel current, $\beta_p$ = 0.65, Ip = 15 MA"); ax[0].legend(fontsize=8)
for bp, col in ((0.65, C1), (1.3, C4)):
    t = store[bp]
    ax[1].plot(rho, t["sq0"]["q"], color=col, ls="--", label=fr"$\beta_p$={bp}, Module 2")
    ax[1].plot(rho, t["sq"]["q"], color=col, label=fr"$\beta_p$={bp}, self-consistent")
ax[1].axhline(1, color=INK2, lw=0.8, ls=":")
ax[1].set_xlabel(r"$\rho = \sqrt{\psi_N}$"); ax[1].set_ylabel("q")
ax[1].set_title("Safety factor with and without bootstrap"); ax[1].legend(fontsize=8)
for bp, col in ((0.65, C1), (1.3, C4)):
    h = store[bp]["hist"]
    dfs = [x["delta_f_bs"] for x in h[1:]]
    mm = [abs(x["f_bs_computed"] - x["f_bs_in_equilibrium"]) for x in h]
    ax[2].semilogy(range(1, len(h)), dfs, "o--", color=col, ms=4, lw=1.2,
                   label=fr"$\beta_p$ = {bp}: change in computed f_bs")
    ax[2].semilogy(range(len(h)), mm, "s-", color=col, ms=4,
                   label=fr"$\beta_p$ = {bp}: computed minus carried by equilibrium")
ax[2].axhline(1e-3, color=INK2, lw=0.8, ls="--")
ax[2].text(1, 1.3e-3, "target 1e-3", color=INK2, fontsize=8)
ax[2].set_xlabel("outer iteration"); ax[2].set_ylabel(r"$|\Delta f_{bs}|$")
ax[2].set_title("Convergence of the bootstrap loop"); ax[2].legend(fontsize=7.5, loc="lower left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig4_self_consistent.png")); plt.close(fig)
log("done")
