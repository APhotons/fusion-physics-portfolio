"""Redraw the beta_p figure with the sourced rule-of-thumb coefficients. Usage: python fig3_v2.py <out-dir>"""
import sys, os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = sys.argv[1]
r = json.load(open(os.path.join(OUT, "results_v2.json")))
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({"figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.grid": True, "grid.color": "#e3e3e3", "grid.linewidth": 0.6, "font.size": 10, "axes.titlesize": 11,
    "axes.titleweight": "bold", "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "legend.frameon": False, "savefig.dpi": 150})
eps = r["eps_aspect"]
rows = r["betap_scan"]["rows"]
bp = np.array([x["betap"] for x in rows]); fb = np.array([x["f_bs"] for x in rows])
sc = r["self_consistent_followup"]["cases"]
fig, ax = plt.subplots(figsize=(6.4, 4.4))
bb = np.linspace(0, 1.45, 50)
ax.fill_between(bb, 0.6 * np.sqrt(eps) * bb, 0.7 * np.sqrt(eps) * bb, color=C2, alpha=0.18,
                label="C = 0.6 to 0.7 (no source found)")
ax.plot(bb, 0.45 * np.sqrt(eps) * bb, color=C2, ls="--", lw=1.3, label="C = 0.45 (Joffrin 2007)")
ax.plot(bb, (1 / 3) * np.sqrt(eps) * bb, color=INK2, ls=":", lw=1.5, label="C = 1/3 (Wesson, Tokamaks)")
ax.plot(bp, fb, "o-", color=C1, label=r"Sauter $\nu^*=0$ on Module 2 equilibria")
ax.plot([0.65, 1.3], [sc["betap_0.65"]["self_consistent"]["f_bs"], sc["betap_1.3"]["self_consistent"]["f_bs"]],
        "D", color=C4, ms=7, label="self-consistent equilibria")
ax.plot([0.65, 1.3], [sc["betap_0.65"]["non_self_consistent"]["IPDG89_estimate"]["f_bs"],
                      sc["betap_1.3"]["non_self_consistent"]["IPDG89_estimate"]["f_bs"]],
        "x", color=INK, ms=8, mew=1.6, label="ITER 1989 guideline scaling")
ax.set_xlabel(r"$\beta_p$"); ax.set_ylabel(r"$f_{bs} = I_{bs}/I_p$")
ax.set_title(r"Bootstrap fraction vs $\beta_p$ (Ip = 15 MA, $\varepsilon$ = 0.32)")
ax.set_xlim(0, 1.45); ax.set_ylim(0, None); ax.legend(fontsize=7.5, loc="upper left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3_fbs_vs_betap_v2.png")); plt.close(fig)
