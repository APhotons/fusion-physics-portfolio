"""make_figs.py : the three Module 13 figures (white background, dpi 150)."""
import os, json, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "out")
C = {"pos": "#257de0", "neg": "#f47230"}
LAB = {"pos": "δ = +0.33", "neg": "δ = −0.33"}
INK, INK2, GRID, AX = "#1f1f1f", "#5c5c5c", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": AX, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white",
                     "axes.facecolor": "white", "legend.frameon": False})

bnd = json.load(open(os.path.join(OUT, "salpha_boundary.json")))
S, A1, A2 = np.array(bnd["s"]), np.array(bnd["alpha1"]), np.array(bnd["alpha2"])
P = {t: np.load(os.path.join(OUT, f"profiles_{t}.npz")) for t in ("pos", "neg")}
crit = json.load(open(os.path.join(OUT, "crit.json")))

# ---------- Fig 1: s-alpha diagram ----------
fig, ax = plt.subplots(figsize=(6.6, 5.4))
ok = np.isfinite(A2)
ax.fill_between(S, A1, np.where(ok, A2, 3.0), color="#f3d6d6", lw=0, zorder=0)
ax.plot(S, A1, color=INK, lw=2, label="First-stability boundary (shooting)")
ax.plot(S[ok], A2[ok], color=INK2, lw=1.5, ls="--", label="Second-stability boundary")
ax.text(1.75, 1.55, "ballooning\nunstable", color="#9b2c2c", ha="center", fontsize=11)
for t in ("pos", "neg"):
    p = P[t]
    m = (p["x"] >= 0.05) & (p["x"] <= 0.95)
    ax.plot(p["s"][m], p["alpha"][m], color=C[t], lw=2, marker="o", ms=4, markevery=6,
            label=f"{LAB[t]}, β_p = 0.65 (β_N = 1.94)")
    for z in (0.3, 0.6, 0.9):
        i = np.argmin(np.abs(p["x"] - z))
        ax.plot(p["s"][i], p["alpha"][i], "o", ms=8, color=C[t], mec="white", mew=1.5, zorder=5)
        dx, dy = (-14, 12) if t == "pos" else (6, -18)
        ax.annotate(f"ψN={z}", (p["s"][i], p["alpha"][i]), textcoords="offset points", xytext=(dx, dy),
                    fontsize=10, color=INK2)
ax.set_xlim(0, 4)
ax.set_ylim(0, 2.6)
ax.set_xlabel("magnetic shear  s = (r/q) dq/dr")
ax.set_ylabel("pressure gradient  α = −2μ₀R₀q² p′ / B₀²")
ax.set_title("Is it ballooning-stable? s–α diagram (CHT 1978 model)", fontsize=12.5, color=INK)
ax.legend(loc="upper left", fontsize=9.5)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig1_s_alpha.png"), dpi=150)
plt.close(fig)

# ---------- Fig 2: Mercier ----------
fig, ax = plt.subplots(figsize=(6.6, 5.0))
ax.axhspan(-1.6, 0, color="#f3d6d6", lw=0, zorder=0)
ax.axhline(0, color=AX, lw=1)
for t in ("pos", "neg"):
    p = P[t]
    m = p["x"] >= 0.04
    ax.plot(p["x"][m], np.clip(p["DM"][m], -1.6, 1), color=C[t], lw=2, label=f"{LAB[t]}: full Mercier")
    ax.plot(p["x"][m], np.clip(p["D_suydam"][m], -1.6, 1), color=C[t], lw=1.2, ls=":",
            label=f"{LAB[t]}: Suydam (cylinder)")
    i1 = np.argmin(np.abs(p["q"] - 1))
    ax.axvline(p["x"][i1], color=C[t], lw=1, ls="--", alpha=0.7)
    ax.text(p["x"][i1] + 0.01, -1.45 if t == "pos" else -1.25, f"q=1 ({LAB[t]})", color=INK2, fontsize=9.5)
ax.text(0.97, 0.27, "pressureless value 1/4", ha="right", va="bottom", fontsize=9.5, color=INK2)
ax.text(0.6, -0.6, "interchange unstable (D_M < 0)", color="#9b2c2c", fontsize=10.5, ha="center")
ax.set_ylim(-1.6, 0.5)
ax.set_xlim(0, 1)
ax.set_xlabel("normalized poloidal flux ψN")
ax.set_ylabel("Mercier index D_M  (stable if > 0)")
ax.set_title("Mercier criterion at β_p = 0.65 (values below −1.6 clipped)", fontsize=12, color=INK)
ax.legend(loc="lower right", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_mercier.png"), dpi=150)
plt.close(fig)

# ---------- Fig 3: beta scan ----------
fig, axs = plt.subplots(2, 1, figsize=(6.6, 7.2), sharex=True)
main = json.load(open(os.path.join(OUT, "main.json")))
for t in ("pos", "neg"):
    rows = crit[t]["low_beta_scan"]
    bN = [r["betaN"] for r in rows]
    br = [r["bal_ratio"] for r in rows]
    dm = [r["DM_min"] for r in rows]
    for r in main["scan"][t]:
        if r["betap_target"] > 0.5:
            f = os.path.join(OUT, f"scan_{t}_bp{r['betap_target']:.2f}.npz")
            q = np.load(f)
            m = (q["x"] >= 0.05) & (q["x"] <= 0.95)
            bN.append(r["betaN"]); br.append(r["max_alpha_over_alpha1"]); dm.append(float(q["DM"][m].min()))
    o = np.argsort(bN)
    bN, br, dm = np.array(bN)[o], np.array(br)[o], np.array(dm)[o]
    axs[0].plot(bN, br, color=C[t], lw=2, marker="o", ms=5, label=LAB[t])
    axs[1].plot(bN, np.clip(dm, -3, 1), color=C[t], lw=2, marker="o", ms=5, label=LAB[t])
    c = crit[t]["ballooning_rmid"]
    axs[0].plot(c["betaN_crit"], 1, "D", ms=9, color=C[t], mec="white", mew=1.5, zorder=5)
    axs[0].annotate(f"β_N,crit = {c['betaN_crit']:.2f}", (c["betaN_crit"], 1), textcoords="offset points",
                    xytext=(12, -16) if t == "pos" else (-40, 14), fontsize=10, color=INK)
    cm = crit[t].get("mercier", {})
    if "betaN_crit" in cm:
        axs[1].plot(cm["betaN_crit"], 0, "D", ms=9, color=C[t], mec="white", mew=1.5, zorder=5)
        axs[1].annotate(f"Mercier onset β_N = {cm['betaN_crit']:.2f}", (cm["betaN_crit"], 0),
                        textcoords="offset points", xytext=(10, 8 if t == "pos" else -18), fontsize=10, color=INK)
for a in axs:
    a.axvspan(2.8, 3.5, color="#e4e4e4", lw=0, zorder=0)
axs[0].text(3.15, 2.05, "Troyon\nβ_N ≈ 2.8–3.5", ha="center", fontsize=9.5, color=INK2)
axs[0].axhline(1, color=INK, lw=1.2)
axs[0].text(9.5, 1.04, "s–α boundary", ha="right", fontsize=9.5, color=INK2)
axs[0].set_ylabel("max over ψN of α / α_crit(s)")
axs[0].set_ylim(0, 2.3)
axs[0].legend(loc="lower right", fontsize=10)
axs[0].set_title("β_p scan at Ip = 15 MA: when does the first surface go unstable?", fontsize=12, color=INK)
axs[1].axhline(0, color=INK, lw=1.2)
axs[1].set_ylabel("min Mercier D_M (0.05 ≤ ψN ≤ 0.95)")
axs[1].set_xlabel("normalized beta  β_N = β_t(%) a B₀ / Ip(MA)")
axs[1].set_ylim(-3.1, 0.6)
axs[1].text(5.0, -2.75, "δ = −0.33: D_M < −3 near the axis at every β scanned (clipped)", ha="center",
            fontsize=9.5, color=INK2)
axs[1].set_xlim(0, 10)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig3_beta_scan.png"), dpi=150)
plt.close(fig)
print("figs done")
