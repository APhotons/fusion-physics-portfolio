"""Figures 4 and 5 and results_v2.json for Module 11b."""
import glob, json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import fullop as fo, theory as th11, theory_chi as tc

OUT = "../out"; RUNS = "../runs_b"
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#8e5bd6"
plt.rcParams.update({"font.size": 13, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
                     "grid.color": GRID, "figure.facecolor": "white", "axes.facecolor": "white",
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2})

# ---------------- fig 4: relaxation to a Maxwellian
V = np.load(f"{OUT}/validation_full.npz"); val = json.load(open(f"{OUT}/validation_full.json"))
t = V["t"]
fig, ax = plt.subplots(2, 1, figsize=(7, 9))
for tag, col, lab in (("hot", C2, "start E = 4 T"), ("cold", C1, "start E = 0.2 T")):
    ax[0].plot(t, V[f"{tag}_meanE"], color=col, label=lab)
ax[0].axhline(1.5, color=INK, lw=1.2, ls="--")
ax[0].text(t[-1], 1.62, "1.5 T", ha="right", color=INK, fontsize=12)
ax[0].set_xlabel("time  (units of 1 / nu_hat)"); ax[0].set_ylabel("mean energy / T")
ax[0].set_title("Energy relaxes to 1.5 T (100,000 test ions)", fontsize=13, loc="left")
ax[0].legend(frameon=False, loc="upper right", bbox_to_anchor=(1, 0.9))
x = np.linspace(0, 8, 400)
edges = np.linspace(0, 8, 41)
for tag, col, lab in (("hot", C2, "from E = 4 T"), ("cold", C1, "from E = 0.2 T")):
    h, _ = np.histogram(V[f"{tag}_final"], edges, density=True)
    ax[1].step(edges[:-1], h, where="post", color=col, lw=1.6, label=lab)
ax[1].plot(x, stats.gamma(1.5).pdf(x), color=INK, lw=1.4, ls="--", label="Maxwellian at T")
ax[1].set_yscale("log"); ax[1].set_ylim(1e-4, 1)
ax[1].set_xlabel("energy / T  at t = 30 / nu_hat"); ax[1].set_ylabel("probability density")
ax[1].set_title("Final energy distribution", fontsize=13, loc="left")
ax[1].legend(frameon=False)
fig.tight_layout(); fig.savefig(f"{OUT}/fig4_energy_relaxation.png", dpi=150); plt.close(fig)

# ---------------- fig 5: chi_i vs nu*
eps = 0.25 / fo.TOK.R0
ft = th11.trapped_fraction(fo.TOK, 0.25)
D_tp, chi_tp, G_tp = tc.tp_coeffs(eps, ft)
B = fo.BRAG_OVER_NUHAT
full = sorted([json.load(open(f)) for f in glob.glob(f"{RUNS}/chi_*.json") if "pitch" not in f and "rstar_only" not in f],
              key=lambda d: d["nustar_i"])
pit = sorted([json.load(open(f)) for f in glob.glob(f"{RUNS}/chi_*_pitchonly.json")],
             key=lambda d: d["nustar_i"])
full = [p for p in full if p["N"] >= 10000]


def K(p, key):   # -> units of eps^1/2 rho_theta^2 nu_ii (same as K2)
    return p[key] / p["unit_q2rho2nuhat_eps15"] / B


fig, ax = plt.subplots(figsize=(7, 6))
nsg = np.logspace(-2.2, 0, 200)
ax.plot(nsg, [tc.K2_CH(eps, n) for n in nsg], color=INK, lw=1.6, label="Chang-Hinton 1982")
ax.axhline(0.66, color=INK2, lw=1.4, ls="--", label="Hinton-Hazeltine banana, 0.66")
ax.axhline(chi_tp / B, color=C3, lw=1.4, ls=":", label="test-particle banana estimate")
if full:
    ns = np.array([p["nustar_i"] for p in full])
    ax.errorbar(ns, [K(p, "chi_r") for p in full], yerr=[K(p, "chi_r_err") for p in full], fmt="o",
                ms=9, color=C1, capsize=4, label="measured chi_i, full operator")
    ax.plot(ns * 0.93, [K(p, "chi") for p in full], "o", ms=8, mfc="white", mec=C1, mew=1.6,
            label="same runs, r* estimator")
if pit:
    ns2 = np.array([p["nustar_i"] for p in pit])
    ax.errorbar(ns2 * 1.08, [K(p, "chi_r") for p in pit], yerr=[K(p, "chi_r_err") for p in pit], fmt="s",
                ms=8, color=C2, capsize=4, label="measured, pitch-angle only")
ax.set_xscale("log"); ax.set_ylim(0, None)
ax.set_xlabel("ion collisionality nu*_i")
ax.set_ylabel("chi_i / (eps^1/2 rho_theta^2 nu_ii)")
ax.set_title("Ion heat diffusivity, r/a = 0.5, T = 1 keV", fontsize=13, loc="left")
ax.legend(frameon=False, fontsize=11, loc="lower left")
fig.tight_layout(); fig.savefig(f"{OUT}/fig5_chi_vs_nustar.png", dpi=150); plt.close(fig)

# ---------------- results_v2.json
old = json.load(open(f"{OUT}/results.json"))
rows = []
for p in full + pit:
    r = dict(p)
    for k in ("chi", "chi_err", "chi_left", "chi_left_err", "chi_frozen", "chi_frozen_err", "D", "D_err",
              "chi_r", "chi_r_err", "chi_r_left", "chi_r_left_err", "D_r", "D_r_err", "Gamma_T"):
        r[k + "_norm_K"] = K(p, k)
    r["K2_CH"] = tc.K2_CH(eps, p["nustar_i"]); r["K2_HH_banana"] = 0.66
    r["K2_tp_banana"] = chi_tp / B
    r["primary_estimator"] = "chi_r (geometric-radius increments, midpoint energy weights)"
    r["chi_over_CH"] = r["chi_r_norm_K"] / r["K2_CH"]; r["chi_over_HH"] = r["chi_r_norm_K"] / 0.66
    r["chi_over_tp"] = r["chi_r_norm_K"] / r["K2_tp_banana"]
    r["D_r_over_tp"] = p["D_r"] / p["unit_q2rho2nuhat_eps15"] / D_tp
    rows.append(r)
old["part_b"] = dict(
    operator="full test-particle: pitch-angle nu_D(v) plus Boozer and Kuo-Petravic energy kick, "
             "nu_E = 2 nu_hat G(x)/x, like-species Maxwellian background, no momentum conservation",
    conventions=dict(nu_hat="n e^4 lnL / (4 pi eps0^2 m^2 v_T^3)", v_T="sqrt(2T/m)",
                     nu_ii="1/tau_i Braginskii = 0.532 nu_hat", nustar_i="nu_ii q R0 / (eps^1.5 v_T)",
                     rho_theta="q rho_T / eps, rho_T = v_T m/(e B0)",
                     chi_norm="chi / (eps^1/2 rho_theta^2 nu_ii), directly comparable with K2"),
    validation=val, theory=dict(eps=eps, f_t=ft, D_tp_U=D_tp, chi_tp_U=chi_tp, GammaT_tp_U=G_tp,
                                K2_tp=chi_tp / B, K2_HH=0.66),
    runs=rows)
json.dump(old, open(f"{OUT}/results_v2.json", "w"), indent=1, default=float)
for r in rows:
    print(r["nustar_i"], r["collide_mode"], "chi_rK", round(r["chi_r_norm_K"], 3), "+-", round(r["chi_r_err_norm_K"], 3),
          "chi_r_left", round(r["chi_r_left_norm_K"], 3), "rstar", round(r["chi_norm_K"], 3), "/CH", round(r["chi_over_CH"], 3),
          "/HH", round(r["chi_over_HH"], 3), "/tp", round(r["chi_over_tp"], 3), "Dr/tp", round(r["D_r_over_tp"], 3),
          "left", round(r["chi_left_norm_K"], 3), "frozen", round(r["chi_frozen_norm_K"], 3),
          "CH", round(r["K2_CH"], 3), "tp", round(r["K2_tp_banana"], 3), 
          "wall", round(r["wall_s"]), "x2f", round(r["mean_x2_final"], 3), "rms", round(r["rms_dr_end"], 4))
