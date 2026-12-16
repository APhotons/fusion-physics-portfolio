"""make_figs.py : figures and results.json from the run outputs in ../out."""
import sys, os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "out")
C = {"pos": "#257de0", "neg": "#f47230"}
LBL = {"pos": "δ = +0.33", "neg": "δ = −0.33"}
plt.rcParams.update({"font.size": 12, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8,
                     "figure.facecolor": "white", "axes.facecolor": "white",
                     "text.color": "#191919", "axes.labelcolor": "#191919"})


def load(name):
    p = os.path.join(OUT, name)
    return json.load(open(p)) if os.path.exists(p) else None


tags = [t for t in ("pos", "neg") if load(f"trapped_{t}_10keV.json")]
TR = {t: load(f"trapped_{t}_10keV.json") for t in tags}
BA = {t: load(f"banana_{t}.json") for t in ("pos", "neg") if load(f"banana_{t}.json")}
FO = {t: load(f"fullorbit_{t}.json") for t in ("pos", "neg") if load(f"fullorbit_{t}.json")}
VA = load("validation.json")
EQ = load("eq_summary.json")

# ------------------------------------------------------------------ fig 1: trapped fraction
fig, axs = plt.subplots(1, 2, figsize=(10, 4.6), gridspec_kw=dict(width_ratios=[1.35, 1]))
ax = axs[0]
for t in tags:
    s = TR[t]["surfaces"]
    x = [r["psiN"] for r in s]
    ax.plot(x, [r["ft_local_pred"] for r in s], "-", color=C[t], lw=2,
            label=f"{LBL[t]}: local formula √(1 − B_launch/B_max)")
    ax.plot(x, [r["ft_fluxsurface_m8"] for r in s], "--", color=C[t], lw=1.5,
            label=f"{LBL[t]}: flux-surface f_t (Module 8)")
    ax.plot(x, [r["ft_orbit"] for r in s], "o", ms=8, color=C[t], mec="white", mew=1.5,
            label=f"{LBL[t]}: guiding-center orbits, 10 keV")
ax.set_xlabel("normalised flux ψ_N of launch surface")
ax.set_ylabel("trapped fraction")
ax.set_title("Trapped fraction, outboard-midplane launch", fontsize=12)
ax.set_ylim(0.25, 0.72)
from matplotlib.lines import Line2D
hs = [Line2D([], [], color=C[t], lw=2, label=LBL[t]) for t in tags]
hs += [Line2D([], [], color="#666666", lw=2, label="local formula √(1 − B_launch/B_max)"),
       Line2D([], [], color="#666666", lw=1.5, ls="--", label="flux-surface f_t (Module 8 code)"),
       Line2D([], [], color="#666666", marker="o", ls="", ms=8, label="guiding-center orbits, 10 keV")]
ax.legend(handles=hs, fontsize=9, loc="lower right", frameon=False)
ax = axs[1]
for t in tags:
    s = TR[t]["surfaces"]
    x = [r["psiN"] for r in s]
    d = [100 * (r["ft_orbit"] - r["ft_local_pred"]) for r in s]
    ax.plot(x, d, "o-", ms=8, lw=2, color=C[t], mec="white", mew=1.5, label=LBL[t])
bw = 100 * TR[tags[0]]["pitch_bin"]
ax.axhspan(-bw, bw, color="#efefef", zorder=0, label=f"± pitch-bin width ({bw:.2f})")
ax.axhline(0, color="#666666", lw=1)
ax.set_xlabel("ψ_N of launch surface")
ax.set_ylabel("orbit − local formula (percentage points)")
ax.set_title("Orbit result minus formula", fontsize=12)
ax.legend(fontsize=9, frameon=False)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig1_trapped_fraction.png"), dpi=150)
plt.close(fig)

# ------------------------------------------------------------------ fig 2: banana orbits and widths
fig, axs = plt.subplots(1, 2, figsize=(10, 5.2), gridspec_kw=dict(width_ratios=[0.85, 1.15]))
ax = axs[0]
for t in BA:
    e = np.load(os.path.join(OUT, f"eq_{t}.npz"))
    Rb, Zb = np.append(e["Rb"], e["Rb"][0]), np.append(e["Zb"], e["Zb"][0])
    ax.plot(Rb, Zb, color=C[t], lw=1.5)
    tr = np.load(os.path.join(OUT, f"banana_traj_{t}_100keV.npz"))
    sel = np.where((tr["frac"] == 0.9) & (tr["sign"] == 1))[0]
    for j in sel:
        ax.plot(tr["R"][:, j], tr["Z"][:, j], color=C[t], lw=1.0)
    ax.plot([float(e["R_axis"])], [float(e["Z_axis"])], "+", color=C[t], ms=10, mew=2)
ax.set_aspect("equal")
ax.set_xlabel("R (m)")
ax.set_ylabel("Z (m)")
ax.set_title("100 keV bananas, λ = 0.9 λ_c\n(ψ_N = 0.1, 0.3, 0.6)", fontsize=11)
ax.grid(False)
ax = axs[1]
mk = {10.0: "o", 100.0: "s"}
for t in BA:
    for E in (10.0, 100.0):
        rows = [r for r in BA[t]["rows"] if r["E_keV"] == E and np.isfinite(r["width_gc_m"])]
        ax.plot([100 * r["width_first_order_m"] for r in rows], [100 * r["width_gc_m"] for r in rows],
                mk[E], ms=7, color=C[t], mec="white", mew=1, label=f"{LBL[t]}, {E:.0f} keV")
lim = [0.3, 9]
lim = [0, 7.5]
ax.plot(lim, lim, color="#666666", lw=1)
ax.text(3.7, 2.9, "measured = estimate", color="#666666", fontsize=9, rotation=0)
ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel("first-order estimate 2 m |v∥| / (e B_pol)  (cm)")
ax.set_ylabel("guiding-center banana width (cm)")
ax.set_title("Banana width at the outboard midplane", fontsize=12)
ax.legend(fontsize=9, frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_banana_width.png"), dpi=150)
plt.close(fig)

# ------------------------------------------------------------------ fig 3: full orbit vs GC + mu
if "pos" in FO:
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.4))
    ax = axs[0]
    d = np.load(os.path.join(OUT, "fo_pos_100keV.npz"))
    ax.plot(d["R"], d["Z"], color="#257de0", lw=3.0, label="full orbit (Boris), its guiding center")
    ax.plot(d["gcR"], d["gcZ"], "--", color="#191919", lw=1.0, label="guiding-center pusher (RK4)")
    ax.set_xlabel("R (m)"); ax.set_ylabel("Z (m)")
    ax.set_title("100 keV deuteron, δ = +0.33, ψ_N = 0.3", fontsize=11)
    ax.set_xlim(6.5, 8.3)
    ax.legend(fontsize=9, frameon=False, loc="upper right")
    ax = axs[1]
    for E, col in ((10, "#257de0"), (100, "#f47230")):
        d = np.load(os.path.join(OUT, f"fo_pos_{E}keV.npz"))
        ax.plot(1e3 * d["t"], 100 * (d["mu"] / d["mu"][0] - 1), color=col, lw=0.8, label=f"{E} keV")
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("μ / μ(0) − 1  (%)")
    ax.set_title("Magnetic moment along the full orbit", fontsize=11)
    ax.legend(fontsize=9, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig3_full_orbit_mu.png"), dpi=150)
    plt.close(fig)

# ------------------------------------------------------------------ results.json
res = dict(module="3b: guiding-center and full-orbit deuterons in Module 2 shaped equilibria",
           equilibria=EQ, validation=VA)
for t in TR:
    res[f"trapped_fraction_10keV_{t}"] = TR[t]
for t in BA:
    rows = BA[t]["rows"]
    ratios = np.array([r["ratio_gc_to_first_order"] for r in rows])
    inv = np.array([abs(r["width_gc_m"] / r["width_invariants_m"] - 1) for r in rows])
    res[f"banana_{t}"] = dict(
        summary=dict(n_orbits=len(rows), all_trapped=all(r["trapped"] for r in rows),
                     ratio_gc_to_first_order_min=float(ratios.min()),
                     ratio_gc_to_first_order_max=float(ratios.max()),
                     ratio_gc_to_first_order_mean=float(ratios.mean()),
                     max_rel_diff_gc_vs_invariant_prediction=float(inv.max()),
                     max_rel_dE=float(max(r["max_rel_dE"] for r in rows)),
                     max_dPphi_over_Qpsiax=float(max(r["max_dPphi_over_Qpsiax"] for r in rows)),
                     width_at_psiN03_lam06_cm={f"{E:.0f}keV": [100 * r["width_gc_m"] for r in rows
                                                if r["psiN"] == 0.3 and r["lam_over_lamc"] == 0.6 and r["E_keV"] == E]
                                               for E in (10.0, 100.0)}),
        rows=rows)
for t in FO:
    for r in FO[t]:
        d = np.load(os.path.join(OUT, f"fo_{t}_{int(r['E_keV'])}keV.npz"))
        tt, mu = d["t"], d["mu"]
        Tg = 2 * np.pi * 3.3435837724e-27 / (1.602176634e-19 * 4.6)   # about one gyro-period
        w = lambda t0: mu[(tt > t0) & (tt < t0 + 5 * Tg)].mean()
        r["mu_rel_change_after_one_bounce_5gyro_avg"] = float(w(r["bounce_time_gc_s"]) / w(0.0) - 1)
    res[f"full_orbit_{t}"] = FO[t]
ft = {}
for t in TR:
    s_ = TR[t]["surfaces"]
    ft[t] = dict(max_abs_orbit_minus_local=float(max(abs(r["ft_orbit"] - r["ft_local_pred"]) for r in s_)),
                 total_undecided=int(sum(r["n_undecided"] for r in s_)),
                 max_rel_dE=float(max(r["max_rel_dE"] for r in s_)))
res["trapped_fraction_summary"] = ft
json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1)
print("ok", list(res.keys()))
