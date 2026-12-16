"""Module 13b figures: fig4 (s-alpha boundary check) and fig5 (q0 > 1 equilibria vs Module 2)."""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
C = {"pos": "#257de0", "neg": "#f47230"}; LAB = {"pos": "δ = +0.33", "neg": "δ = −0.33"}
INK, INK2, GRID, AX = "#1f1f1f", "#5c5c5c", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": AX, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white",
                     "axes.facecolor": "white", "legend.frameon": False})
b = json.load(open(os.path.join(OUT, "salpha_boundary.json"))); S, A1 = np.array(b["s"]), np.array(b["alpha1"])
fd = json.load(open(os.path.join(OUT, "check_fd.json")))
# ---------- Fig 4 ----------
fig, ax = plt.subplots(figsize=(6.4, 5.6))
m = S <= 2.05
ax.plot(S[m], A1[m], color=INK, lw=2, label="My shooting code (θ_max = 40π to 80π)")
ss = np.linspace(0, 2.05, 50)
ax.plot(ss, 0.6 * ss, color=C["pos"], lw=2, ls="--", label="Rule of thumb α = 0.6 s (Beyer, ITER lecture)")
ax.plot([0.15, 1.2], [0.5, 0.5], color=C["neg"], lw=2, ls=":", label="CHT 1978 text: \"roughly\" α ≈ 0.5")
for sv, mk in ((0.5, "o"), (1.0, "o"), (2.0, "o")):
    v = [fd[f"s{sv}_L{L}pi"] for L in (10, 20, 40)]
    ax.plot([sv] * 3, v, "s", ms=6, mfc="white", mec=INK2, mew=1.5, zorder=4,
            label="Finite-difference check, box ±10π, ±20π, ±40π" if sv == 0.5 else None)
ax.plot(1.0, 0.6094, "o", ms=9, color=INK, mec="white", mew=1.5, zorder=5)
ax.annotate("s = 1: α_crit = 0.609", (1.0, 0.6094), xytext=(0.55, 0.72), fontsize=11, color=INK,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=1))
ax.text(0.45, 1.0, "ballooning unstable\n(above the curve)", color="#9b2c2c", fontsize=10.5, ha="center")
ax.set_xlim(0, 2.05); ax.set_ylim(0, 1.3)
ax.set_xlabel("magnetic shear s"); ax.set_ylabel("critical pressure gradient α_crit")
ax.set_title("Checking the s–α first-stability boundary", fontsize=12.5, color=INK)
ax.legend(loc="lower right", fontsize=8.6)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig4_salpha_check.png"), dpi=150); plt.close(fig)
# ---------- Fig 5 ----------
old = {t: np.load(os.path.join(OUT, f"profiles_{t}.npz")) for t in C}
new = {t: np.load(os.path.join(OUT, f"q0prof_{t}_H0.10.npz")) for t in C}
fig, axs = plt.subplots(3, 1, figsize=(6.4, 10.5), sharex=True)
for t in C:
    for P, ls, tag in ((old[t], ":", "Module 2 (q0 < 1)"), (new[t], "-", "broadened J (q0 > 1)")):
        mm = P["x"] >= 0.04
        axs[0].plot(P["x"], P["q"], color=C[t], ls=ls, lw=2, label=f"{LAB[t]}, {tag}")
        axs[1].plot(P["x"][mm], np.clip(P["DM"][mm], -1.6, 1.2), color=C[t], ls=ls, lw=2)
        r = P["ratio"]; axs[2].plot(P["x"][mm], np.clip(r[mm], 0, 3), color=C[t], ls=ls, lw=2)
axs[0].axhline(1, color=AX, lw=1); axs[0].set_ylabel("safety factor q"); axs[0].legend(fontsize=9, loc="upper left")
axs[0].set_title("Module 2 vs broadened-current equilibria, β_p = 0.65", fontsize=12.5, color=INK)
axs[1].axhspan(-1.6, 0, color="#f3d6d6", lw=0, zorder=0); axs[1].axhline(0, color=AX, lw=1)
axs[1].set_ylim(-1.6, 1.2); axs[1].set_ylabel("Mercier D_M (stable > 0)")
axs[1].text(0.6, -1.0, "interchange unstable", color="#9b2c2c", fontsize=10.5, ha="center")
axs[2].axhspan(1, 3, color="#f3d6d6", lw=0, zorder=0); axs[2].axhline(1, color=AX, lw=1)
axs[2].set_ylim(0, 3); axs[2].set_ylabel("α / α_crit(s)  (stable < 1)")
axs[2].text(0.75, 2.6, "ballooning unstable (s–α)", color="#9b2c2c", fontsize=10.5, ha="center")
axs[2].set_xlabel("normalized poloidal flux ψN"); axs[2].set_xlim(0, 1)
for a in axs[1:]: a.text(0.99, 0.02, "values clipped to the axis range", transform=a.transAxes, ha="right", fontsize=8.5, color=INK2)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig5_q0_above_1.png"), dpi=150); plt.close(fig)
