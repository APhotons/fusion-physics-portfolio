"""
run_ped.py : Module 8 follow-up 2 driver (H-mode pedestal). Usage: python run_ped.py <m2-dir> <out-dir>
"""
import sys, os, json, time
import numpy as np

M2, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, M2)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics, MU0  # noqa
import bootstrap as bs  # noqa
import selfconsistent as scm  # noqa
import pedestal as pd  # noqa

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
NR = int(os.environ.get("NR", 257))
NS = 480
XS = (np.arange(NS) + 0.5) / NS
bnd = MillerBoundary(R0, A, KAPPA, DELTA)


def log(m):
    print(f"[{time.time() - T0:6.1f}s] {m}", flush=True)


def fsum(dI):
    return float(np.sum(dI) / NS)


h = pd.tune_h(0.30)
PP = pd.PedestalProfiles(h=h)
res = dict(settings=dict(nR=NR, n_surfaces=NS, betap=BETAP, Ip_MA=15.0,
                         pressure_shape="P = (1 - psiN)^2 + h [S(psiN) - S(1)], S = (1 - tanh((psiN - 0.97)/0.025))/2",
                         h=h, x_mid=PP.xm, w=PP.w, pedestal_full_width_psiN=2 * PP.w, pedestal_top_psiN=PP.x_top,
                         p_top_over_p_axis=PP.ped_ratio(),
                         density_shape="n = n_ped g/g(x_top), g = 0.4 + 0.6 U(psiN) + 0.2 (1 - psiN^2), U = tanh step at the same place",
                         kinetic_cases=dict(A="n_ped = 0.8e20 m^-3 assumed, T from p = 2 n T",
                                            B="T_ped = 4.5 keV assumed, n from p = 2 n T"),
                         assumptions="Te = Ti, ne = ni, Zeff = 1, p = 0 on the fixed boundary (so T -> 0 there)"))
log(f"h = {h:.4f}, p_top/p_axis = {PP.ped_ratio():.3f}")


def analyse(eq, label):
    d, _, _ = diagnostics(eq)
    sq = bs.surface_quantities(eq, XS)
    rho, s = pd.shear(sq, eq.psi_axis)
    out = dict(q0=d["q0"], q95=d["q95"], q_edge=d["q_edge"], li3=d["li3"], betap=d["betap"],
               betat=d["betat"], betaN=d["betaN"], p0_kPa=d["p0_Pa"] / 1e3, Ip_rel_err=d["Ip_rel_err"],
               p_top_kPa=float(eq.p_func(PP.x_top)) / 1e3 if isinstance(eq.meta["profiles"], pd.PedestalProfiles) else None,
               shear_at_psiN={str(x): float(np.interp(x, XS, s)) for x in (0.5, 0.8, 0.9, 0.94, 0.96, 0.98)},
               q_at_psiN={str(x): float(np.interp(x, XS, sq["q"])) for x in (0.5, 0.8, 0.9, 0.94, 0.96, 0.98)})
    m = (XS > 0.85) & (XS < 0.995)
    out["shear_min_in_0p85_0p995"] = float(s[m].min())
    out["shear_min_psiN"] = float(XS[m][np.argmin(s[m])])
    log(f"  [{label}] q0={d['q0']:.4f} q95={d['q95']:.4f} li3={d['li3']:.4f} s(0.9)={out['shear_at_psiN']['0.9']:.3f} "
        f"s(0.96)={out['shear_at_psiN']['0.96']:.3f} s_min(edge)={out['shear_min_in_0p85_0p995']:.3f}@{out['shear_min_psiN']:.3f}")
    return d, sq, rho, s, out


def bs_summary(eq, sq, b, label):
    dI = bs.toroidal_current_from_jB(b["jB_bs"], sq)
    j = b["jB_bs"] / B0 / 1e6
    ped = XS > 0.85
    core = XS <= 0.85
    o = dict(f_bs=fsum(dI) / IP, I_bs_MA=fsum(dI) / 1e6,
             I_bs_pedestal_region_MA=float(np.sum(dI[ped]) / NS) / 1e6,
             edge_peak_MA_m2=float(j[ped].max()), edge_peak_psiN=float(XS[ped][np.argmax(j[ped])]),
             core_peak_MA_m2=float(j[core].max()), core_peak_psiN=float(XS[core][np.argmax(j[core])]),
             n_ped_m3=float(b["n_ped"]), T_top_keV=float(np.interp(PP.x_top, XS, b["Te_eV"])) / 1e3,
             n_top_m3=float(np.interp(PP.x_top, XS, b["ne"])),
             T0_keV=float(b["Te_eV"][0]) / 1e3, n0_m3=float(b["ne"][0]),
             nu_star_e_at={str(x): float(np.interp(x, XS, b["nue"])) for x in (0.5, 0.9, 0.945, 0.97, 0.99)},
             T_keV_at={str(x): float(np.interp(x, XS, b["Te_eV"])) / 1e3 for x in (0.5, 0.9, 0.945, 0.97, 0.99)})
    log(f"  [{label}] f_bs={o['f_bs']:.4f} edge peak {o['edge_peak_MA_m2']:.3f} MA/m2 @ psiN {o['edge_peak_psiN']:.3f}; "
        f"I_ped={o['I_bs_pedestal_region_MA']:.3f} MA; T_top={o['T_top_keV']:.2f} keV n_top={o['n_top_m3']:.2e} "
        f"nu*e(0.97)={o['nu_star_e_at']['0.97']:.3g}")
    return o


# --- reference: Module 2 profile, no pedestal ---
log("Reference (Module 2 profile)")
P2 = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
eq_ref = solve_equilibrium(bnd, NR, IP, BETAP, B0, P2, R0=R0, a=A)
eq_ref.meta["profiles"] = P2
_, sq_ref, rho_ref, s_ref, o_ref = analyse(eq_ref, "Module 2, no pedestal")
res["reference_no_pedestal"] = o_ref

# --- pedestal with the Module 2 fixed FF' shape (shows the artefact) ---
log("Pedestal equilibrium, Module 2 fixed FF' shape (no parallel-current constraint)")
eq_fix = solve_equilibrium(bnd, NR, IP, BETAP, B0, PP, R0=R0, a=A)
eq_fix.meta["profiles"] = PP
_, sq_fix, _, s_fix, o_fix = analyse(eq_fix, "pedestal, fixed FF' shape")
jB_fix = scm.jB_total(eq_fix, sq_fix, scm.Table(XS, np.zeros_like(XS)))
o_fix["edge_total_jpar_peak_MA_m2"] = float((jB_fix / B0 / 1e6)[XS > 0.85].max())
res["pedestal_fixed_FFprime_shape"] = o_fix

kin = {"A": pd.Kinetics(PP, "n_ped", n_ped=0.8e20), "B": pd.Kinetics(PP, "T_ped", T_ped_keV=4.5)}


def run_sc(lab, f):
    log(f"Parallel-current-constrained solve: {lab}")
    eq, sq, b, FFbs, hist, n_tol = scm.self_consistent(bnd, NR, IP, BETAP, B0, PP, R0, A, XS, log=log,
                                                       bs_func=f, edge="extrap", max_outer=30,
                                                       cancel_pprime=True)
    mism = [abs(x["f_bs_computed"] - x["f_bs_in_equilibrium"]) for x in hist]
    d, sq, rho, s, o = analyse(eq, lab)
    o.update(outer_iterations=len(hist) - 1, final_mismatch=mism[-1],
             outer_iterations_to_mismatch_below_1em3=next((i for i, v in enumerate(mism) if v < 1e-3), None),
             q0_history=[x["q0"] for x in hist], history=hist, converged=bool(mism[-1] < 1e-3 and hist[-1]["delta_f_bs"] < 1e-5))
    return eq, sq, s, b, FFbs, o


# --- baseline: parallel current = smooth driven part only (no bootstrap) ---
zero = lambda eq, sq: dict(jB_bs=np.zeros_like(sq["x"]))
eq0, sq0, s0, _, FF0, o0 = run_sc("pedestal, no bootstrap in current", zero)
o0.pop("final_mismatch"); o0.pop("outer_iterations_to_mismatch_below_1em3")
o0["converged"] = True  # table change < 1e-4 is the stop test here (no bootstrap)
jB0 = scm.jB_total(eq0, sq0, FF0)
o0["edge_total_jpar_peak_MA_m2"] = float((jB0 / B0 / 1e6)[XS > 0.85].max())
bsr, store0 = {}, {}
for k, K in kin.items():
    for coll in (False, True):
        lab = f"case {k}, {'finite nu*' if coll else 'nu* = 0'}"
        b = pd.sauter_jB(eq0, sq0, K, collisional=coll)
        bsr[lab] = bs_summary(eq0, sq0, b, "on no-bootstrap equilibrium, " + lab)
        store0[lab] = b
o0["bootstrap_computed_on_top"] = bsr
res["pedestal_no_bootstrap_in_current"] = o0
json.dump(res, open(os.path.join(OUT, "results_ped_partial.json"), "w"), indent=1, default=float)

# --- self-consistent with bootstrap ---
sc, store_sc = {}, {}
for k, coll in (("A", True), ("A", False), ("B", True)):
    lab = f"case {k}, {'finite nu*' if coll else 'nu* = 0'}"
    K = kin[k]
    f = (lambda eq, sq, K=K, coll=coll: pd.sauter_jB(eq, sq, K, collisional=coll))
    try:
        eq, sq, s, b, FFbs, o = run_sc("SC " + lab, f)
        o["bootstrap"] = bs_summary(eq, sq, b, "SC " + lab)
        sc[lab] = o
        store_sc[lab] = dict(sq=sq, s=s, b=b, jB_tot=scm.jB_total(eq, sq, FFbs), eq=eq)
    except Exception as ex:   # report, do not hide
        sc[lab] = dict(converged=False, error=repr(ex))
        log(f"  FAILED: {ex!r}")
    res["pedestal_self_consistent"] = sc
    json.dump(res, open(os.path.join(OUT, "results_ped_partial.json"), "w"), indent=1, default=float)

res["runtime_s"] = time.time() - T0
json.dump(res, open(os.path.join(OUT, f"results_ped_nR{NR}.json"), "w"), indent=1, default=float)

# --- figure ---
log("Figure")
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
bA = store0["case A, finite nu*"]
pA = eq0.p_func(XS) / 1e3
ax0b = ax[0].twinx()
ax[0].plot(XS, pA, color=INK, label="pressure (kPa)")
ax[0].plot(XS, eq_ref.p_func(XS) / 1e3, color=INK2, ls=":", lw=1.3, label="Module 2 pressure (kPa)")
ax0b.plot(XS, bA["Te_eV"] / 1e3, color=C2, label=r"T, case A (keV)")
ax0b.plot(XS, store0["case B, finite nu*"]["Te_eV"] / 1e3, color=C2, ls="--", label=r"T, case B (keV)")
ax0b.plot(XS, bA["ne"] / 1e19, color=C3, label=r"n, case A ($10^{19}$ m$^{-3}$)")
ax0b.plot(XS, store0["case B, finite nu*"]["ne"] / 1e19, color=C3, ls="--", label=r"n, case B ($10^{19}$ m$^{-3}$)")
ax0b.spines["right"].set_visible(True); ax0b.grid(False)
ax[0].set_xlabel(r"$\psi_N$"); ax[0].set_ylabel("pressure (kPa)"); ax0b.set_ylabel("T (keV), n (1e19 m^-3)")
h1, l1 = ax[0].get_legend_handles_labels(); h2, l2 = ax0b.get_legend_handles_labels()
ax[0].legend(h1 + h2, l1 + l2, fontsize=7.5, loc="upper right")
ax[0].set_title(r"H-mode pedestal profiles ($\beta_p$ = 0.65)")
key = "case A, finite nu*"
if key in store_sc:
    t = store_sc[key]
    ax[1].plot(XS, t["jB_tot"] / B0 / 1e6, color=C1, label="total, self-consistent (case A, finite ν*)")
ax[1].plot(XS, jB0 / B0 / 1e6, color=C1, ls="--", lw=1.3, label="total, no bootstrap in current")
SRC = store_sc if all(k in store_sc for k in ("case A, nu* = 0", "case A, finite nu*", "case B, finite nu*")) else store0
ax[1].plot(XS, SRC["case A, nu* = 0"]["b" if SRC is store_sc else "jB_bs"]["jB_bs"] / B0 / 1e6 if SRC is store_sc else SRC["case A, nu* = 0"]["jB_bs"] / B0 / 1e6, color=C4, label="bootstrap, ν* = 0")
ax[1].plot(XS, (SRC["case A, finite nu*"]["b"]["jB_bs"] if SRC is store_sc else SRC["case A, finite nu*"]["jB_bs"]) / B0 / 1e6, color=C2, label="bootstrap, finite ν*, case A (n_ped 0.8e20)")
ax[1].plot(XS, (SRC["case B, finite nu*"]["b"]["jB_bs"] if SRC is store_sc else SRC["case B, finite nu*"]["jB_bs"]) / B0 / 1e6, color=C2, ls="--", label="bootstrap, finite ν*, case B (T_ped 4.5 keV)")
ax[1].plot(XS, bs.bootstrap_profile(eq_ref, sq_ref)["jB_bs"] / B0 / 1e6, color=INK2, ls=":", lw=1.3,
           label="bootstrap, Module 2 profile (no pedestal)")
ax[1].set_xlim(0.6, 1.0)
ax[1].set_xlabel(r"$\psi_N$"); ax[1].set_ylabel(r"$\langle j\cdot B\rangle/B_0$  (MA/m$^2$)")
ax[1].set_title("Edge parallel current (self-consistent equilibria)"); ax[1].legend(fontsize=7.5, loc="upper left")
ax[2].plot(XS, s_ref, color=INK2, ls=":", lw=1.3, label="Module 2 (no pedestal)")
ax[2].plot(XS, s0, color=C1, ls="--", label="pedestal, no bootstrap in current")
if key in store_sc:
    ax[2].plot(XS, store_sc[key]["s"], color=C1, label="pedestal, self-consistent (case A, finite ν*)")
if "case A, nu* = 0" in store_sc:
    ax[2].plot(XS, store_sc["case A, nu* = 0"]["s"], color=C4, lw=1.3, label="pedestal, self-consistent, ν* = 0")
ax[2].axvspan(PP.x_top, 1.0, color=C2, alpha=0.08)
ax[2].set_xlim(0.6, 1.0)
ax[2].set_xlabel(r"$\psi_N$"); ax[2].set_ylabel(r"magnetic shear $s = (\rho/q)\,dq/d\rho$")
ax[2].set_title("Magnetic shear near the edge"); ax[2].legend(fontsize=7.5, loc="upper left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, f"fig5_pedestal_nR{NR}.png")); plt.close(fig)
log("done")
