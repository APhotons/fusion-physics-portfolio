"""Figures and results_heat.json for the Module 11 heat-transport extension."""
import glob, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import collide as c, heat as h, theory_heat as th, orbits as ob

OUT = "../out_heat"; RUNS = "../runs_heat"
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
                     "grid.color": GRID, "figure.facecolor": "white", "axes.facecolor": "white",
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2})
tok = c.TOK; r0 = 0.25
val = json.load(open(f"{OUT}/validation_heat.json"))
V = np.load(f"{OUT}/validation_heat.npz")

# ---------- fig 4: operator relaxation
fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.4, 7.6), dpi=130)
for tag, col, lab in (("A", C2, "start E = 4 T"), ("B", C1, "start E = 0.2 T")):
    a1.plot(V[f"{tag}_t"], V[f"{tag}_mE"], color=col, label=lab)
a1.axhline(1.5, color=INK, lw=1.2, ls="--")
a1.text(30, 1.62, "1.5 T (Maxwellian)", color=INK, fontsize=11, ha="center")
a1.set_xlabel(r"time $\hat\nu t$"); a1.set_ylabel("mean energy / T")
a1.set_ylim(0, 4.2); a1.set_xlim(0, 40)
a1.legend(frameon=False, loc="upper right", fontsize=11)
a1.set_title("Monoenergetic beams relax to the background\n100,000 markers each, no field motion",
             fontsize=12, color=INK)
Ef = V["A_Efinal"]
bins = np.linspace(0, 8, 41)
hh, be = np.histogram(Ef, bins=bins, density=True)
bc = 0.5 * (be[1:] + be[:-1])
a2.bar(bc, hh, width=(be[1] - be[0]) * 0.9, color=C2, alpha=0.75, lw=0, label=r"markers at $\hat\nu t$ = 40")
xx = np.linspace(0.001, 8, 400)
a2.plot(xx, stats.gamma(1.5).pdf(xx), color=INK, lw=1.6, ls="--", label=r"Maxwellian $2\sqrt{E/\pi}\,e^{-E}$")
A = val["A_hot_beam"]
a2.text(4.2, 0.30, f"mean = {A['meanE_final']:.3f} T\n(target 1.5)\nKS distance {A['KS_D']:.4f}",
        color=INK, fontsize=11)
a2.set_xlabel("energy / T"); a2.set_ylabel("probability density")
a2.legend(frameon=False, loc="upper right", fontsize=10)
a2.set_title("Energy distribution of the E = 4 T beam at the end", fontsize=12, color=INK)
fig.tight_layout(); fig.savefig(f"{OUT}/fig4_energy_relaxation.png"); plt.close(fig)

# ---------- load scan
pts = [json.load(open(f)) for f in glob.glob(f"{RUNS}/heat_*.json")]
full = sorted([p for p in pts if p["mode"] == "full" and p["T_keV"] == 0.01], key=lambda d: d["nustar"])
pit = sorted([p for p in pts if p["mode"] == "pitch" and p["T_keV"] == 0.01], key=lambda d: d["nustar"])
vT = np.sqrt(2 * 0.01 * ob.KEV / c.M)
_, info = h.chang_hinton_chi(1.0, tok, r0, vT)
# unit: chi in units of sqrt(eps) rho_theta^2 / tau_i at nu* = 1 scales with nu*; use dimensionless
# K = chi / (sqrt(eps) rho_theta^2 / tau_i), which depends on nu* only through the formula.
def unit(ns):
    _, inf = h.chang_hinton_chi(ns, tok, r0, vT)
    return np.sqrt(inf["eps"]) * inf["rho_theta"] ** 2 * inf["inv_tau_i"]


xx = np.logspace(-2.2, 2.8, 120)
K_ch = np.array([h.chang_hinton_chi(x, tok, r0, vT)[0] / unit(x) for x in xx])
refs = [th.pitch_only_refs(x, tok, r0, vT) for x in xx]
Kb = np.array([r["chi_banana"] for r in refs]) / np.array([unit(x) for x in xx])
Kp = np.array([r["chi_plateau"] for r in refs]) / np.array([unit(x) for x in xx])
Kps = np.array([r["chi_PS"] for r in refs]) / np.array([unit(x) for x in xx])

# ---------- fig 5: chi vs nu*
fig, ax = plt.subplots(figsize=(6.6, 5.2), dpi=130)
ax.plot(xx, K_ch, color=INK, lw=2, label="Chang-Hinton 1982 formula")
m = Kb < 30
ax.plot(xx[m], Kb[m], color=INK2, lw=1.1, ls="--")
ax.plot(xx, Kp, color=INK2, lw=1.1, ls=":")
mm = Kps > 0.05
ax.plot(xx[mm], Kps[mm], color=INK2, lw=1.1, ls="-.")
ax.text(0.0068, Kb[0] * 1.1, "test-particle\nbanana", color=INK2, fontsize=9)
ax.text(500, Kps[-1] * 1.2, "test-particle PS", color=INK2, fontsize=9, ha="right")
ip = np.argmin(np.abs(xx - 2.0))
ax.text(2.4, Kp[ip], "test-particle plateau", color=INK2, fontsize=9)
if full:
    ns = np.array([p["nustar"] for p in full])
    K = np.array([p["chi"] / unit(p["nustar"]) for p in full]); eK = np.array([p["chi_err"] / unit(p["nustar"]) for p in full])
    ax.errorbar(ns, K, yerr=2 * eK, fmt="o", ms=8, color=C1, mec="white", mew=1.5, lw=1.5, capsize=0,
                label="measured, pitch + energy scattering")
if pit:
    ns2 = np.array([p["nustar"] for p in pit])
    K2 = np.array([p["chi"] / unit(p["nustar"]) for p in pit]); eK2 = np.array([p["chi_err"] / unit(p["nustar"]) for p in pit])
    ax.errorbar(ns2, K2, yerr=2 * eK2, fmt="s", ms=7, color=C2, mfc="white", mew=1.5, lw=1.2, capsize=0,
                label="measured, pitch-angle only")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(0.006, 600); ax.set_ylim(0.01, 20)
ax.set_xlabel(r"ion collisionality $\nu^*_i$ (Hinton-Hazeltine definition)")
ax.set_ylabel(r"$\chi_i \,/\, (\epsilon^{1/2} \rho_\theta^2 / \tau_i)$")
ax.set_title("Ion heat diffusivity vs collisionality, r/a = 0.5\nbars = 2 s.e.; gray = Maxwellian-averaged Module 11 asymptotes",
             fontsize=11.5, color=INK)
ax.legend(frameon=False, loc="upper left", fontsize=10)
fig.tight_layout(); fig.savefig(f"{OUT}/fig5_chi_vs_nustar.png"); plt.close(fig)

# ---------- fig 6: D full vs pitch-only
fig, ax = plt.subplots(figsize=(6.6, 5.0), dpi=130)
uD = lambda ns: info["rho_theta"] ** 2 * np.sqrt(info["eps"]) * h.chang_hinton_chi(ns, tok, r0, vT)[1]["inv_tau_i"]
Db = np.array([r["D_banana"] for r in refs]) / np.array([uD(x) for x in xx])
Dp = np.array([r["D_plateau"] for r in refs]) / np.array([uD(x) for x in xx])
Dps = np.array([r["D_PS"] for r in refs]) / np.array([uD(x) for x in xx])
m = Db < 10
ax.plot(xx[m], Db[m], color=INK2, lw=1.1, ls="--")
ax.plot(xx, Dp, color=INK2, lw=1.1, ls=":")
mm = Dps > 0.02
ax.plot(xx[mm], Dps[mm], color=INK2, lw=1.1, ls="-.")
if full:
    ax.errorbar(ns, [p["D"] / uD(p["nustar"]) for p in full], yerr=[2 * p["D_err"] / uD(p["nustar"]) for p in full],
                fmt="o", ms=8, color=C1, mec="white", mew=1.5, lw=1.5, capsize=0, label="pitch + energy scattering")
if pit:
    ax.errorbar(ns2, [p["D"] / uD(p["nustar"]) for p in pit], yerr=[2 * p["D_err"] / uD(p["nustar"]) for p in pit],
                fmt="s", ms=7, color=C2, mfc="white", mew=1.5, lw=1.2, capsize=0, label="pitch-angle only")
ax.text(0.0075, Db[0] * 1.12, "test-particle banana", color=INK2, fontsize=9)
ax.text(500, Dps[-1] * 1.2, "test-particle PS", color=INK2, fontsize=9, ha="right")
ip = np.argmin(np.abs(xx - 2.0))
ax.text(2.4, Dp[ip], "test-particle plateau", color=INK2, fontsize=9)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.006, 600); ax.set_ylim(0.01, 10)
ax.set_xlabel(r"ion collisionality $\nu^*_i$")
ax.set_ylabel(r"$D \,/\, (\epsilon^{1/2} \rho_\theta^2 / \tau_i)$")
ax.set_title("Particle diffusion of a Maxwellian test population\ngray = Maxwellian-averaged Module 11 asymptotes",
             fontsize=11.5, color=INK)
ax.legend(frameon=False, loc="upper left", fontsize=10)
fig.tight_layout(); fig.savefig(f"{OUT}/fig6_D_full_vs_pitch.png"); plt.close(fig)

# ---------- results json
def row(p):
    u = unit(p["nustar"])
    ref = th.pitch_only_refs(p["nustar"], tok, r0, vT)
    return dict(nustar=p["nustar"], mode=p["mode"], N=p["N"], nuhat=p["nuhat"], T_run=p["T_run"],
                orbit_dt=p["orbit_dt"], n_c=p["n_c"], wall_s=p["wall_s"],
                chi=p["chi"], chi_err=p["chi_err"], chi_CH=p["chi_CH"], chi_over_CH=p["chi_over_CH"],
                chi_over_CH_err=p["chi_err"] / p["chi_CH"], K_chi=p["chi"] / u, K_CH=p["chi_CH"] / u,
                D=p["D"], D_err=p["D_err"], D_geom=p["D_geom"], D_geom_err=p["D_geom_err"],
                L_h1=p["L_h1"], L_h1_err=p["L_h1_err"],
                D_rstar_msd=p["D_rstar_msd"], D_rstar_msd_err=p["D_rstar_msd_err"],
                chi_rstar_msd=p["chi_rstar_msd"], chi_rstar_msd_err=p["chi_rstar_msd_err"],
                D_rstar_origin=p["D_origin"], chi_rstar_origin=p["chi_rstar_origin"],
                lag_sensitivity=p["lag_sensitivity"],
                chi_ref_banana=ref["chi_banana"], chi_ref_plateau=ref["chi_plateau"], chi_ref_PS=ref["chi_PS"],
                D_ref_banana=ref["D_banana"], D_ref_plateau=ref["D_plateau"], D_ref_PS=ref["D_PS"],
                rk4_dE_max=p["rk4_dE_max"], meanE_end_over_T=p["meanE_end_over_T"],
                meanE_all_over_T=p["meanE_all_over_T"], rms_X1_end=p["rms_X1_end"], r_max=p["r_max"])


chi1, inf1 = h.chang_hinton_chi(1.0, tok, r0, vT)
res = dict(module="M11 extension: energy scattering and ion heat diffusivity",
           setup=dict(R0=tok.R0, a=tok.a, B0=tok.B0, q0=tok.q0, qa=tok.qa, species="deuteron", r0=r0,
                      T_background_keV=0.01, vT=vT, eps=inf1["eps"], q=inf1["q"], rho_T=inf1["rho"],
                      rho_theta=inf1["rho_theta"], f1_B0sq_over_Bsq=inf1["f1"], f2_inv_Bsq_over_B0sq=inf1["f2"],
                      tau_i_times_nuhat=h.tau_i_over_nuhat(),
                      nustar_definition="nu*_i = sqrt(m/T) q R0 / (tau_i eps^1.5), tau_i = 3 sqrt(m) T^1.5 (4 pi eps0)^2 / (4 sqrt(pi) n e^4 lnL)",
                      chi_definition="chi = L_hh = 0.5 d/d(tau) <(X_g(t0+tau) - X_g(t0))^2>, X_g = sum over orbit steps of (x^2 - 5/2) dr, same multiple-origin estimator and lag window as D; q = -n chi dT/dr at fixed pressure",
                      D_definition="0.5 d/d(tau) <(r(t0+tau) - r(t0))^2>, geometric minor radius r, averaged over all time origins t0 and particles, slope over lags 0.3 to 0.5 of the run length",
                      L_h1_definition="same estimator applied to Cov(X_g, r) increments",
                      CH_formula="chi = sqrt(eps) rho_theta^2 / tau_i * [ (0.66 + 1.88 sqrt(eps) - 1.54 eps)/(1 + 1.03 sqrt(nu*) + 0.31 nu*) * <B0^2/B^2> + 0.59 nu* eps/(1 + 0.74 nu* eps^1.5) * (<B0^2/B^2> - 1/<B^2/B0^2>) ]",
                      CH_formula_source="Chang and Hinton, Phys. Fluids 25, 1493 (1982), alpha = 0 (no impurities), as implemented in the XGC analysis library (xgc_analysis.analysis.transport.neoclassical, _hh_ch); not checked against the original paper text"),
           validation=val, scan_full=[row(p) for p in full], scan_pitch_only=[row(p) for p in pit])
json.dump(res, open(f"{OUT}/results_heat.json", "w"), indent=1)
for p in full + pit:
    r = row(p)
    print(f"{p['mode']:5s} nu*={p['nustar']:7.3g} chi={p['chi']:.3e}+-{p['chi_err']:.1e} CH={p['chi_CH']:.3e} "
          f"ratio={p['chi_over_CH']:.3f}+-{r['chi_over_CH_err']:.3f} D={p['D']:.3e}+-{p['D_err']:.1e} Dgeom={p['D_geom']:.3e} "
          f"Lh1={p['L_h1']:.2e} <E>={p['meanE_all_over_T']:.3f} dE_rk4={p['rk4_dE_max']:.1e} wall={p['wall_s']:.0f}")
