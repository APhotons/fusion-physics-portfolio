"""
run_m8.py : Module 8 driver. Bootstrap current and q profile from the Module 2
Grad-Shafranov equilibria. Usage: python run_m8.py <path-to-m2-code-dir> <out-dir>
"""
import sys, os, json, time
import numpy as np

M2 = sys.argv[1]
OUT = sys.argv[2]
sys.path.insert(0, M2)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics, MU0  # noqa
import bootstrap as bs  # noqa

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
R0, A, B0, IP, KAPPA, DELTA, BETAP = 6.2, 2.0, 5.3, 15e6, 1.7, 0.33, 0.65
PROF = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
N_MAIN = 257
NS = 240                                     # number of flux surfaces (midpoint rule in psiN)
XS = (np.arange(NS) + 0.5) / NS
res = {"settings": dict(R0_m=R0, a_m=A, B0_T=B0, Ip_MA=IP / 1e6, kappa=KAPPA, delta=DELTA,
                        betap=BETAP, nR=N_MAIN, n_surfaces=NS, ntheta=512, nlambda=256,
                        Zeff=1.0, Te_eq_Ti=True, n0_m3=1.0e20,
                        pprime_profile="(1 - psiN)", ffprime_profile="(1 - psiN^2)")}


def log(m):
    print(f"[{time.time() - T0:6.1f}s] {m}", flush=True)


def solve(betap, nR=N_MAIN, kappa=KAPPA, delta=DELTA, R0_=R0, a_=A, B0_=B0, Ip_=IP):
    b = MillerBoundary(R0_, a_, kappa, delta)
    eq = solve_equilibrium(b, nR, Ip_, betap, B0_, PROF, R0=R0_, a=a_)
    eq.meta["profiles"] = PROF
    return eq


def analyse(eq, density="base: n = n0 (1 - 0.3 psiN^2)", collisional=False, xs=XS, sq=None):
    sq = sq or bs.surface_quantities(eq, xs)
    b = bs.bootstrap_profile(eq, sq, density=density, collisional=collisional)
    dI_bs = bs.toroidal_current_from_jB(b["jB_bs"], sq)
    dI_eq = bs.equilibrium_dI(eq, sq)
    dI_eqjB = bs.toroidal_current_from_jB(b["jB_eq"], sq)
    dx = 1.0 / xs.size
    out = dict(I_bs=float(np.sum(dI_bs) * dx), I_eq=float(np.sum(dI_eq) * dx),
               I_eq_from_jB=float(np.sum(dI_eqjB) * dx), V=float(np.sum(sq["dVdpsiN"]) * dx))
    out["f_bs"] = out["I_bs"] / eq.Ip_target
    return sq, b, out, dI_bs, dI_eq


# ===========================================================================
# 1. Validation: trapped fraction, large-aspect-ratio circular limit
# ===========================================================================
log("Validation 1: trapped fraction, analytic circular model")
eps_v = np.array([1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.2, 0.3, 0.5])
ft_v = bs.ft_circular_analytic(eps_v)
ft_v_n512 = bs.ft_circular_analytic(eps_v, nlam=512, ntheta=4096)
val_ft = dict(eps=eps_v.tolist(), ft_exact=ft_v.tolist(),
              ratio_to_1p46sqrt_eps=(ft_v / (1.46 * np.sqrt(eps_v))).tolist(),
              linliu_miller_fit=bs.ft_linliu_miller(eps_v).tolist(),
              ratio_to_linliu_miller=(ft_v / bs.ft_linliu_miller(eps_v)).tolist(),
              quadrature_change_nlam512_ntheta4096=float(np.max(np.abs(ft_v_n512 - ft_v))))
for e, f in zip(eps_v, ft_v):
    log(f"  eps={e:.0e}  ft={f:.6f}  ft/(1.46 sqrt eps)={f / (1.46 * np.sqrt(e)):.4f}  "
        f"ft/LinLiu-Miller={f / bs.ft_linliu_miller(e):.4f}")

# same check through the full equilibrium pipeline: circular, very large aspect ratio
log("Validation 2: trapped fraction through the GS pipeline (circular, R0/a = 50)")
b_c = MillerBoundary(50.0, 1.0, 1.0, 0.0)
eq_c = solve_equilibrium(b_c, 129, 0.2e6, 0.1, 5.0, PROF, R0=50.0, a=1.0)
eq_c.meta["profiles"] = PROF
xc = np.array([0.05, 0.2, 0.5, 0.8, 0.95])
sqc = bs.surface_quantities(eq_c, xc)
ft_c_model = bs.ft_circular_analytic(sqc["eps"])
val_ft_gs = dict(R0_m=50.0, a_m=1.0, psiN=xc.tolist(), eps_surface=sqc["eps"].tolist(),
                 ft_pipeline=sqc["ft"].tolist(), ft_analytic_same_eps=ft_c_model.tolist(),
                 rel_diff=((sqc["ft"] - ft_c_model) / ft_c_model).tolist(),
                 ratio_to_1p46sqrt_eps=(sqc["ft"] / (1.46 * np.sqrt(sqc["eps"]))).tolist())
log(f"  pipeline vs analytic rel diff: {np.round(val_ft_gs['rel_diff'], 5)}")
res["validation_trapped_fraction_circular_model"] = val_ft
res["validation_trapped_fraction_gs_pipeline_R0_over_a_50"] = val_ft_gs

# ===========================================================================
# 2. ITER-like base case
# ===========================================================================
log("Base case solve")
eq = solve(BETAP)
d, _, _ = diagnostics(eq)
log(f"  q0={d['q0']:.4f} q95={d['q95']:.4f} betap={d['betap']:.4f} li3={d['li3']:.4f}")
sq, b, out, dI_bs, dI_eq = analyse(eq)
log(f"  I_bs={out['I_bs'] / 1e6:.3f} MA  f_bs={out['f_bs']:.4f}  I_eq(check)={out['I_eq'] / 1e6:.4f} MA")

# q validation: ray integral at 0.95, direct field-line ODE, Module 2 values
log("Validation 3: q from direct field-line integration")
qchk = []
for x0 in (0.1, 0.5, 0.95):
    q_ray = float(eq.q_profile([x0])[0])
    q_fl, drift = bs.q_field_line(eq, x0, nturns=3)
    qchk.append(dict(psiN=x0, q_ray_integral=q_ray, q_field_line_ODE=q_fl,
                     rel_diff=(q_fl - q_ray) / q_ray, psiN_drift_after_3_turns=drift))
    log(f"  psiN={x0}: q_ray={q_ray:.5f} q_fieldline={q_fl:.5f} drift={drift:.1e}")
q_extrap = float(np.polyval(np.polyfit(XS[:20], sq["q"][:20], 2), 0.0))
res["validation_q"] = dict(module2_reported=dict(q0=0.88, q95=2.73),
                           this_run=dict(q0_hessian=d["q0"], q95=d["q95"], q_edge=d["q_edge"],
                                         q0_extrapolated_from_profile=q_extrap),
                           field_line_checks=qchk)
res["validation_volume_current"] = dict(
    volume_from_surfaces_m3=out["V"], volume_from_grid_m3=d["volume_m3"],
    volume_rel_diff=(out["V"] - d["volume_m3"]) / d["volume_m3"],
    Ip_from_surface_integral_of_Jphi_MA=out["I_eq"] / 1e6,
    Ip_rel_err=(out["I_eq"] - IP) / IP,
    Ip_from_K_B_formula_applied_to_equilibrium_jB_MA=out["I_eq_from_jB"] / 1e6,
    Ip_from_K_B_rel_err=(out["I_eq_from_jB"] - IP) / IP,
    expected_K_B_deficit_from_diamagnetic_current_MA=float(np.sum(
        eq.meta["a_p"] * PROF.fp(XS) * (1 - sq["F"] ** 2 * sq["R2inv"] / sq["B2avg"]) * sq["dVdpsiN"] / (2 * np.pi)) / NS / 1e6),
    note="K B formula counts only current carried parallel to B; the gap is the net toroidal part of the "
         "diamagnetic current, p' <B_p^2>/<B^2>, which is an exact identity check")
log(f"  volume rel diff {res['validation_volume_current']['volume_rel_diff']:.2e}; "
    f"Ip from surfaces {out['I_eq'] / 1e6:.4f} MA; from K B formula {out['I_eq_from_jB'] / 1e6:.4f} MA")

# convergence of f_bs in surfaces and grid
log("Convergence checks")
_, _, o2, _, _ = analyse(eq, xs=(np.arange(480) + 0.5) / 480)
eq129 = solve(BETAP, nR=129)
_, _, o3, _, _ = analyse(eq129)
res["convergence"] = dict(f_bs_257_240surf=out["f_bs"], f_bs_257_480surf=o2["f_bs"],
                          f_bs_129_240surf=o3["f_bs"])
log(f"  f_bs: {out['f_bs']:.5f} (480 surf {o2['f_bs']:.5f}, nR129 {o3['f_bs']:.5f})")

# density-split and collisionality sensitivity
sens = {}
for dens in ["base: n = n0 (1 - 0.3 psiN^2)", "flat n", "n ~ sqrt(p) (half the gradient in n)"]:
    for coll in (False, True):
        _, bb, oo, _, _ = analyse(eq, density=dens, collisional=coll, sq=sq)
        key = f"{dens} | {'finite nu* (Sauter)' if coll else 'nu* = 0'}"
        sens[key] = oo["f_bs"]
        log(f"  {key}: f_bs={oo['f_bs']:.4f}")
res["sensitivity_f_bs"] = sens
_, b_coll, o_coll, dI_bs_coll, _ = analyse(eq, collisional=True, sq=sq)

# profile tables
def at(arr, xv):
    return float(np.interp(xv, XS, arr))


idx_pts = [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99]
rho = np.sqrt(XS)
res["base_case"] = dict(
    diagnostics_module2=dict(q0=d["q0"], q95=d["q95"], q_edge=d["q_edge"], betap=d["betap"],
                             betat=d["betat"], betaN=d["betaN"], li3=d["li3"], p0_kPa=d["p0_Pa"] / 1e3,
                             R_axis_m=d["R_axis_m"]),
    I_bs_MA=out["I_bs"] / 1e6, f_bs=out["f_bs"],
    I_bs_finite_collisionality_MA=o_coll["I_bs"] / 1e6, f_bs_finite_collisionality=o_coll["f_bs"],
    T0_keV=float(b["Te_eV"][0] / 1e3), ne0_m3=float(b["ne"][0]),
    profiles_at_psiN={str(xv): dict(q=at(sq["q"], xv), eps=at(sq["eps"], xv), ft=at(sq["ft"], xv),
                                    ft_1p46sqrt_eps=at(1.46 * np.sqrt(sq["eps"]), xv),
                                    jbs_par_MA_m2=at(b["jB_bs"] / B0, xv) / 1e6,
                                    jeq_par_MA_m2=at(b["jB_eq"] / B0, xv) / 1e6,
                                    jbs_over_jeq=at(b["jB_bs"] / b["jB_eq"], xv),
                                    Te_keV=at(b["Te_eV"], xv) / 1e3, nu_star_e=at(b_coll["nue"], xv),
                                    L31=at(b["L31"], xv), L32=at(b["L32"], xv), alpha=at(b["alpha"], xv))
                      for xv in idx_pts},
    ft_over_1p46sqrt_eps_range=[float(np.min(sq["ft"] / (1.46 * np.sqrt(sq["eps"])))),
                                float(np.max(sq["ft"] / (1.46 * np.sqrt(sq["eps"]))))],
    peak_jbs_psiN=float(XS[np.argmax(b["jB_bs"])]),
    peak_jbs_par_MA_m2=float(b["jB_bs"].max() / B0 / 1e6),
    I_bs_alt_def_int_jBbs_over_B0_dA_MA=float(np.sum(b["jB_bs"] / B0 * sq["Rinv"] * sq["dVdpsiN"] / (2 * np.pi)) / NS / 1e6),
    I_bs_fraction_outside_psiN_0p5=float(np.sum(dI_bs[XS > 0.5]) / np.sum(dI_bs)),
    bs_current_pieces_MA=dict(
        L31_dlnp=float(np.sum(bs.toroidal_current_from_jB(b["L31_term"], sq)) / NS / 1e6),
        L32_dlnT=float(np.sum(bs.toroidal_current_from_jB(b["L32_term"], sq)) / NS / 1e6),
        L34_alpha_dlnTi=float(np.sum(bs.toroidal_current_from_jB(b["L34_term"], sq)) / NS / 1e6)),
)
res["eps_aspect"] = A / R0
log(f"  peak j_bs at psiN={res['base_case']['peak_jbs_psiN']:.3f}; pieces {res['base_case']['bs_current_pieces_MA']}")

json.dump(res, open(os.path.join(OUT, "results_partial.json"), "w"), indent=1)

# ===========================================================================
# 3. beta_p scan
# ===========================================================================
log("beta_p scan")
scan = []
eps_a = A / R0
for bp in (0.3, 0.65, 1.0, 1.3):
    e = eq if bp == BETAP else solve(bp)
    dd, _, _ = diagnostics(e, nq=10)
    s_, b_, o_, _, _ = analyse(e)
    _, _, oc, _, _ = analyse(e, collisional=True, sq=s_)
    row = dict(betap_target=bp, betap=dd["betap"], betaN=dd["betaN"], q0=dd["q0"], q95=dd["q95"],
               li3=dd["li3"], f_bs=o_["f_bs"], f_bs_finite_nu=oc["f_bs"],
               C_eff=o_["f_bs"] / (np.sqrt(eps_a) * dd["betap"]),
               estimate_C0p6=0.6 * np.sqrt(eps_a) * dd["betap"],
               estimate_C0p7=0.7 * np.sqrt(eps_a) * dd["betap"])
    scan.append(row)
    log(f"  betap={dd['betap']:.3f} q0={dd['q0']:.3f} q95={dd['q95']:.3f} f_bs={o_['f_bs']:.4f} "
        f"C_eff={row['C_eff']:.3f}")
bps = np.array([r["betap"] for r in scan])
fbs = np.array([r["f_bs"] for r in scan])
slope, icpt = np.polyfit(bps, fbs, 1)
pw = np.polyfit(np.log(bps), np.log(fbs), 1)
res["betap_scan"] = dict(rows=scan, linear_fit_slope=float(slope), linear_fit_intercept=float(icpt),
                         powerlaw_exponent=float(pw[0]),
                         C_fit_through_origin=float(np.sum(fbs * bps) / np.sum(bps ** 2) / np.sqrt(eps_a)),
                         estimate_reference="f_bs ~ C sqrt(eps) beta_p, C ~ 0.6 to 0.7 (order-of-magnitude "
                                            "textbook estimate; e.g. Wesson, Tokamaks, 4th ed., Sec. 4.9). "
                                            "C depends on profile peaking, so treat as rough.")
log(f"  fit: slope {slope:.4f}, power-law exponent {pw[0]:.3f}, C_fit {res['betap_scan']['C_fit_through_origin']:.3f}")
res["runtime_s"] = time.time() - T0
json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1)

# ===========================================================================
# 4. Figures
# ===========================================================================
log("Figures")
# Fig 1: q, f_t, validation
fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.0))
ax[0].plot(rho, sq["q"], color=C1, label="q (field-line integral)")
ax[0].axhline(1, color=INK2, lw=0.8, ls=":")
ax[0].plot([0], [d["q0"]], "o", color=C2, label=f"q0 = {d['q0']:.2f} (axis Hessian)")
ax[0].plot([np.sqrt(0.95)], [d["q95"]], "s", color=C3, label=f"q95 = {d['q95']:.2f}")
for c in qchk:
    ax[0].plot([np.sqrt(c["psiN"])], [c["q_field_line_ODE"]], "x", color=INK, ms=8, mew=1.5)
ax[0].plot([], [], "x", color=INK, label="3-D field-line ODE check")
ax[0].set_xlabel(r"$\rho = \sqrt{\psi_N}$"); ax[0].set_ylabel("q")
ax[0].set_title("Safety factor, ITER-like base case"); ax[0].legend(fontsize=8)
ax[1].plot(rho, sq["ft"], color=C1, label=r"exact $f_t$ (flux-surface, $\lambda$ integral)")
ax[1].plot(rho, 1.46 * np.sqrt(sq["eps"]), color=C2, ls="--", label=r"$1.46\sqrt{\varepsilon}$")
ax[1].plot(rho, bs.ft_linliu_miller(sq["eps"]), color=C3, ls=":", label="Lin-Liu and Miller circular fit")
ax[1].set_xlabel(r"$\rho = \sqrt{\psi_N}$"); ax[1].set_ylabel("trapped fraction")
ax[1].set_title("Trapped-particle fraction"); ax[1].legend(fontsize=8)
ee = np.logspace(-4, np.log10(0.5), 40)
ff = bs.ft_circular_analytic(ee)
ax[2].semilogx(ee, ff / (1.46 * np.sqrt(ee)), color=C1, label=r"exact / $1.46\sqrt{\varepsilon}$")
ax[2].semilogx(ee, ff / bs.ft_linliu_miller(ee), color=C3, ls=":", label="exact / Lin-Liu and Miller")
ax[2].semilogx(sqc["eps"], np.array(val_ft_gs["ratio_to_1p46sqrt_eps"]), "o", color=C2,
               label="GS pipeline, circular R0/a = 50")
ax[2].axhline(1, color=INK2, lw=0.8)
ax[2].set_xlabel(r"inverse aspect ratio $\varepsilon$"); ax[2].set_ylabel("ratio")
ax[2].set_title("Validation: circular large-aspect-ratio limit"); ax[2].legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig1_q_trapped_fraction.png")); plt.close(fig)

# Fig 2: current profiles
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2))
ax[0].plot(rho, b["jB_eq"] / B0 / 1e6, color=C1, label=r"equilibrium $\langle j\cdot B\rangle/B_0$")
ax[0].plot(rho, b["jB_bs"] / B0 / 1e6, color=C2, label=r"bootstrap, Sauter $\nu^*=0$")
ax[0].plot(rho, b_coll["jB_bs"] / B0 / 1e6, color=C2, ls="--", label=r"bootstrap, Sauter finite $\nu^*$")
ax[0].set_xlabel(r"$\rho = \sqrt{\psi_N}$"); ax[0].set_ylabel(r"$j_\parallel$  (MA/m$^2$)")
ax[0].set_title(f"Parallel current: f_bs = {out['f_bs']:.3f} ({out['I_bs'] / 1e6:.2f} MA of 15 MA)")
ax[0].legend(fontsize=8)
for key, col, lab in (("L31_term", C1, r"$L_{31}\,\partial\ln p$"), ("L32_term", C3, r"$L_{32}\,\partial\ln T_e$"),
                      ("L34_term", C4, r"$L_{34}\alpha\,\partial\ln T_i$")):
    ax[1].plot(rho, b[key] / B0 / 1e6, color=col, label=lab)
ax[1].plot(rho, b["jB_bs"] / B0 / 1e6, color=INK, lw=1.2, label="total")
ax[1].axhline(0, color=INK2, lw=0.8)
ax[1].set_xlabel(r"$\rho = \sqrt{\psi_N}$"); ax[1].set_ylabel(r"$j_{bs,\parallel}$  (MA/m$^2$)")
ax[1].set_title(r"Bootstrap pieces ($\nu^*=0$, $T_e=T_i$, $Z=1$)"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2_current_profiles.png")); plt.close(fig)

# Fig 3: beta_p scan
fig, ax = plt.subplots(figsize=(5.8, 4.2))
bb = np.linspace(0, 1.45, 50)
ax.fill_between(bb, 0.6 * np.sqrt(eps_a) * bb, 0.7 * np.sqrt(eps_a) * bb, color=C2, alpha=0.2,
                label=r"estimate $C\sqrt{\varepsilon}\beta_p$, C = 0.6 to 0.7")
ax.plot(bps, fbs, "o-", color=C1, label=r"Sauter $\nu^*=0$ on GS equilibria")
ax.plot(bps, [r["f_bs_finite_nu"] for r in scan], "s--", color=C3, label=r"Sauter finite $\nu^*$")
ax.set_xlabel(r"$\beta_p$"); ax.set_ylabel(r"$f_{bs} = I_{bs}/I_p$")
ax.set_title(r"Bootstrap fraction vs $\beta_p$ (Ip = 15 MA fixed)"); ax.legend(fontsize=8)
ax.set_xlim(0, 1.45); ax.set_ylim(0, None)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3_fbs_vs_betap.png")); plt.close(fig)
log("done")
