"""make_figs.py : Module 15 figures (white background, dpi 150, stacked panels for phone width)."""
from pathlib import Path as _PortfolioPath
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/src'))
from field import ShapedField

OUT = os.path.join(os.path.dirname(HERE), "out")
COL = {100: "#257de0", 500: "#f47230", 1000: "#00b894"}
EN = [100, 500, 1000]
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "legend.fontsize": 11,
                     "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.0,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8})
TXT2 = "#666666"

bj = json.load(open(os.path.join(OUT, "beam.json")))
cp = np.load(os.path.join(OUT, "chord_profiles.npz"))
f = ShapedField(os.path.join(OUT, "eq_pos.npz"))

# ---------------- Figure 1: attenuation and deposition
fig, ax = plt.subplots(2, 1, figsize=(6.4, 8.6))
inside = cp["psiN"] < 1
s0 = cp["s"][inside][0]
for E in EN:
    b = bj["beams"][f"{E}keV"]
    sh = b["shine_through"]
    ax[0].semilogy(cp["s"] - s0, cp[f"I_{E}"], color=COL[E],
                   label=f"{E} keV: shine-through {sh:.1e}" if sh > 1e-12 else f"{E} keV: shine-through < 1e-12")
    e = np.array(b["dep_hist_psiN_edges"]); h = np.array(b["dep_frac_per_bin"])
    ax[1].step(e[:-1], h / np.diff(e), where="post", color=COL[E], label=f"{E} keV, mean psiN {b['mean_psiN_birth']:.2f}")
ax[0].set_xlim(-0.5, cp["s"][inside][-1] - s0 + 0.5)
ax[0].set_ylim(1e-5, 1.5)
ax[0].set_xlabel("distance along beam from plasma edge (m)")
ax[0].set_ylabel("neutral beam fraction remaining")
ax[0].set_title("(a) Beam attenuation, tangential chord R_tan = 5.3 m")
ax[0].legend(loc="lower left", frameon=False)
ax[1].set_xlabel("normalized poloidal flux psiN (0 = axis, 1 = edge)")
ax[1].set_ylabel("ionized fraction per unit psiN")
ax[1].set_title("(b) Where the fast ions are born")
ax[1].set_xlim(0, 1)
ax[1].legend(loc="upper left", frameon=False)
fig.text(0.01, 0.005, "Suzuki et al. 1998 stopping fit; pure D, ne0 = 1e20 m^-3, Te0 = 20 keV (assumed profiles)",
         fontsize=9, color=TXT2)
fig.tight_layout(rect=(0, 0.02, 1, 1))
fig.savefig(os.path.join(OUT, "fig1_deposition.png"), dpi=150)
plt.close(fig)

# ---------------- Figure 2: orbits + energy budget
S = {E: json.load(open(os.path.join(OUT, f"slow_{E}keV.json"))) for E in EN}
fig, ax = plt.subplots(2, 1, figsize=(6.4, 9.4), gridspec_kw=dict(height_ratios=[1.25, 1]))
ax[0].plot(f.Rb, f.Zb, color="#999999", lw=1.2)
d = np.load(os.path.join(OUT, "slow_1000keV.npz"))
keys = sorted([k for k in d.files if k.startswith("traj_")], key=lambda k: int(k.split("_")[1]))
cmap = plt.get_cmap("viridis")
sc = None
for k in keys:
    tr = d[k]
    if tr.size == 0:
        continue
    sc = ax[0].scatter(tr[:, 1], tr[:, 2], c=tr[:, 3], s=1.2, cmap=cmap, vmin=0, vmax=1000, rasterized=True)
ax[0].plot(f.R_axis, f.Z_axis, "+", color="#191919", ms=10)
ax[0].set_aspect("equal")
ax[0].set_xlabel("R (m)"); ax[0].set_ylabel("Z (m)")
ax[0].set_title("(a) Four 1 MeV beam ions slowing down (GC orbits)")
if sc is not None:
    cb = fig.colorbar(sc, ax=ax[0], shrink=0.8, pad=0.02)
    cb.set_label("ion energy (keV)")
ax[0].grid(False)
labels = ["to electrons", "to ions", "left at 1.5 T", "lost (psiN = 1)"]
keysW = ["frac_to_electrons", "frac_to_ions", "frac_thermalized_residual", "lost_energy_frac"]
cols = ["#257de0", "#f47230", "#bbbbbb", "#ec4647"]
y = np.arange(len(EN))
left = np.zeros(len(EN))
for lab, kk, cc in zip(labels, keysW, cols):
    v = np.array([S[E][kk] for E in EN])
    ax[1].barh(y, v, left=left, color=cc, edgecolor="white", linewidth=2, height=0.6, label=lab)
    left += v
for j, E in enumerate(EN):
    an = S[E]["ion_share_analytic_birthpoint"]
    ax[1].plot([S[E]["frac_to_electrons"] + 0] * 1, [j], alpha=0)
    ax[1].text(1.01, j, f"ions {S[E]['frac_to_ions']*100:.0f}%\nStix {an*100:.0f}%", va="center", fontsize=10)
ax[1].set_yticks(y, [f"{E} keV" for E in EN])
ax[1].set_xlim(0, 1)
ax[1].set_xlabel("fraction of beam-ion energy")
ax[1].set_title("(b) Where the beam-ion energy goes", loc="left")
ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False)
ax[1].grid(False)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_slowing.png"), dpi=150)
plt.close(fig)

# ---------------- Figure 3: heating profiles
fig, ax = plt.subplots(2, 1, figsize=(6.4, 8.2), sharex=True)
edges = np.linspace(0, 1, 41)
for E in EN:
    dd = np.load(os.path.join(OUT, f"slow_{E}keV.npz"))
    tot = np.sum(dd["E0"])
    ax[0].plot(0.5 * (edges[1:] + edges[:-1]), dd["pe_prof"] / tot / np.diff(edges), color=COL[E], label=f"{E} keV")
    ax[1].plot(0.5 * (edges[1:] + edges[:-1]), dd["pi_prof"] / tot / np.diff(edges), color=COL[E], label=f"{E} keV")
ax[0].set_title("(a) Electron heating by beam ions")
ax[1].set_title("(b) Ion heating by beam ions")
for a in ax:
    a.set_ylabel("fraction of beam power per unit psiN")
    a.legend(frameon=False)
ax[1].set_xlabel("normalized poloidal flux psiN")
ax[1].set_xlim(0, 1)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig3_heating_profiles.png"), dpi=150)
plt.close(fig)
print("figs done")
