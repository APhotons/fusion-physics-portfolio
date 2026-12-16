"""make_figs.py : Kadomtsev crash on the Module 2 profile (with the base-case Te), figures,
and results.json."""
import os, sys, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
from scipy.special import j0, jn_zeros
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from sawlib import *

OUT = os.path.join(HERE, "..", "out")
BLUE, ORANGE, AQUA, TXT, TXT2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": TXT2, "axes.labelcolor": TXT,
                     "xtick.color": TXT2, "ytick.color": TXT2, "axes.spines.top": False,
                     "axes.spines.right": False, "lines.linewidth": 2, "figure.facecolor": "white",
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8})
B0, R0 = 5.3, 6.2
base = json.load(open(os.path.join(OUT, "cycles_base.json")))
ALPHA, TE0, TF = base["Te_alpha"], base["Te0_keV"], base["Te_floor_keV"]

# ---------- Kadomtsev crash on the Module 2 q profile ----------
m2 = np.load(os.path.join(OUT, "q_module2.npz"))
qf = PchipInterpolator(m2["rho"], m2["q"])
g = Grid(float(m2["a_eq"]), 1200); r = g.r
psi = psi_from_q(r, qf(r), B0, R0)
T = TF + (TE0 - TF) * (1 - (r / g.a)**2) ** ALPHA
q_pre = q_of_psi(g, psi, B0, R0)
psi_n, T_n, info = kadomtsev(g, psi, T, B0, R0)
q_post = q_of_psi(g, psi_n, B0, R0)
hs_pre = psi - psi[0] - B0 * r**2 / (2 * R0)
hs_post = psi_n - psi_n[0] - B0 * r**2 / (2 * R0) + (psi_n[0] - psi[0])
I_pre = 2 * np.pi * r * np.gradient(psi, r, edge_order=2) / MU0
I_post = 2 * np.pi * r * np.gradient(psi_n, r, edge_order=2) / MU0
im = np.searchsorted(r, info["r_mix"]) - 2
m2crash = dict(info, q0_pre=float(q_pre[0]), q0_post=float(q_post[0]),
               q_max_inside_rmix_post=float(q_post[r < info["r_mix"] - 2 * g.dr].max()),
               q_just_outside_rmix=float(np.interp(info["r_mix"] + 2 * g.dr, r, q_pre)),
               rmix_over_r1=info["r_mix"] / info["r1"],
               T0_pre_keV=float(T[0]), T0_post_keV=float(T_n[0]),
               I_total_MA=float(I_pre[-1] / 1e6),
               I_total_rel_err=float((I_post[-1] - I_pre[-1]) / I_pre[-1]),
               I_inside_rmix_pre_MA=float(I_pre[im] / 1e6), I_inside_rmix_post_MA=float(I_post[im] / 1e6),
               sheet_current_at_rmix_MA=float((I_pre[im] - I_post[im]) / 1e6),
               Te_profile="Te = 1 + 19 (1 - (r/a)^2)^alpha keV, alpha = %.3f" % ALPHA)

fig, ax = plt.subplots(3, 1, figsize=(6, 9.6), sharex=True)
xm = 1.9
for a_, y0, y1, lab in ((ax[0], hs_pre * 1e3, hs_post * 1e3, "helical flux ψ* (mWb/m)"),
                        (ax[1], q_pre, q_post, "safety factor q"),
                        (ax[2], T, T_n, "electron temperature (keV)")):
    a_.plot(r, y0, color=BLUE, label="before crash")
    a_.plot(r, y1, color=ORANGE, label="after crash", ls="-")
    a_.set_ylabel(lab)
    for xv in (info["r1"], info["r_mix"]):
        a_.axvline(xv, color=TXT2, lw=0.9, ls=":")
ax[0].set_ylim(-5, 38)
ax[1].set_ylim(0.85, 1.45); ax[1].axhline(1, color=TXT2, lw=0.8)
ax[2].set_xlim(0, xm); ax[2].set_xlabel("area-equivalent minor radius r (m)")
ax[0].text(info["r1"], ax[0].get_ylim()[1], f" r1 = {info['r1']:.3f} m", va="top", color=TXT, fontsize=10)
ax[0].text(info["r_mix"], 30, f" r_mix = {info['r_mix']:.3f} m", va="top", color=TXT, fontsize=10)
ax[2].legend(frameon=False, loc="upper right")
ax[0].set_title("Kadomtsev crash of the Module 2 q profile", color=TXT, fontsize=12, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig1_kadomtsev_crash.png"), dpi=150); plt.close(fig)

# ---------- sawtooth trace ----------
tr = np.load(os.path.join(OUT, "cycles_base.npz"))["trace"]
fig, ax = plt.subplots(3, 1, figsize=(6, 9.6))
m = tr[:, 0] <= 700
ax[0].plot(tr[m, 0], tr[m, 1], color=BLUE)
ax[0].axhline(1, color=TXT2, lw=0.8); ax[0].axhline(0.95, color=TXT2, lw=0.8, ls="--")
ax[0].text(690, 0.947, "trigger q0 = 0.95", ha="right", va="top", color=TXT2, fontsize=9)
ax[0].set_ylabel("central q0"); ax[0].set_xlabel("time (s)")
ax[0].set_title("Sawtooth cycles (base case, Δq = 0.05)", color=TXT, fontsize=12, loc="left")
ax[1].plot(tr[m, 0], tr[m, 2], color=ORANGE)
ax[1].set_ylabel("central Te (keV)"); ax[1].set_xlabel("time (s)")
# ramp time vs trigger depth
rows = []
for tag in ("dq02", "base", "dq08"):
    d = json.load(open(os.path.join(OUT, f"cycles_{tag}.json")))
    rows.append((d["dq_trig"], np.mean(d["ramp_times_s"][1:]),
                 np.mean([c["tauR_classic_s"] for c in d["crashes"][1:]]),
                 np.mean([c["shear_at_r1"] for c in d["crashes"][1:]])))
rows = np.array(rows)
ax[2].plot(rows[:, 0], rows[:, 1], "o-", color=BLUE, ms=8, label="simulated ramp time")
for x, y in rows[:, :2]:
    ax[2].annotate(f"{y:.0f} s", (x, y), textcoords="offset points", xytext=(6, -14), fontsize=9, color=TXT)
ax[2].set_xlabel("trigger depth Δq (crash when q0 < 1 − Δq)")
ax[2].set_ylabel("ramp time (s)")
ax[2].text(0.02, 0.95, f"classic μ0 r1²/η(0) ≈ {rows[:, 2].min():.0f} to {rows[:, 2].max():.0f} s",
           transform=ax[2].transAxes, va="top", color=TXT2, fontsize=9)
ax[2].set_xlim(0, 0.1); ax[2].set_ylim(0, 300)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2_sawtooth_trace.png"), dpi=150); plt.close(fig)

# ---------- validation figure ----------
val = json.load(open(os.path.join(OUT, "validation.json")))
fig, ax = plt.subplots(2, 1, figsize=(6, 7.2))
a, q0 = 2.0, 0.9
gg = Grid(a, 400); rr = gg.r
psi_p = (B0 / (R0 * q0)) * (rr**2 / 2 - rr**4 / (8 * a**2))
pn, _, inf = kadomtsev(gg, psi_p, np.ones_like(rr), B0, R0, check=False)
qn = q_of_psi(gg, pn, B0, R0)
rmx = np.sqrt(2) * a * np.sqrt(2 * (1 - q0))
ri = rr[rr < rmx]
ax[0].plot(rr, q0 / (1 - rr**2 / (2 * a**2)), color=BLUE, label="before (parabolic j)")
ax[0].plot(rr[::8], qn[::8], "o", color=ORANGE, ms=5, label="after, numerical")
ax[0].plot(ri, 1 / (1 - ri**2 / (8 * a**2 * q0)), color=TXT, lw=1, label="after, analytic")
ax[0].axvline(rmx, color=TXT2, lw=0.9, ls=":")
ax[0].text(rmx, 1.45, " r_mix = √2 r1", color=TXT, fontsize=9, va="top")
ax[0].set_xlim(0, 1.6); ax[0].set_ylim(0.85, 1.5)
ax[0].set_xlabel("r (m)"); ax[0].set_ylabel("q"); ax[0].legend(frameon=False, loc="upper left", fontsize=9)
ax[0].set_title("Validation: parabolic current (q0 = 0.9) and Bessel decay", color=TXT, fontsize=12, loc="left")
cb = val["c_bessel"]
ax[1].loglog([c["N"] for c in cb], [c["rel_err"] for c in cb], "o-", color=BLUE, ms=8)
ax[1].axhline(0.01, color=TXT2, lw=0.9, ls="--"); ax[1].text(110, 0.012, "1% target", color=TXT2, fontsize=9)
ax[1].set_xlabel("radial grid points N"); ax[1].set_ylabel("relative error, J0 decay rate")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3_validation.png"), dpi=150); plt.close(fig)

# ---------- results.json ----------
cyc = {}
for tag in ("base", "dq02", "dq08", "chi03", "chi3", "conv"):
    d = json.load(open(os.path.join(OUT, f"cycles_{tag}.json")))
    cs = d["crashes"]
    cyc[tag] = dict(dq_trig=d["dq_trig"], chi=d["chi"], N=d["N"], n_crashes=d["n_crashes"],
                    ramp_times_s=d["ramp_times_s"],
                    r1_at_trigger_m=[c["r1"] for c in cs[1:]], r_mix_m=[c["r_mix"] for c in cs[1:]],
                    T0_post_keV=[c["T0_post"] for c in cs[1:]],
                    shear_at_r1_at_trigger=[c["shear_at_r1"] for c in cs[1:]],
                    tauR_classic_s=[c["tauR_classic_s"] for c in cs[1:]],
                    first_crash=dict(r1=cs[0]["r1"], r_mix=cs[0]["r_mix"], T0_post=cs[0]["T0_post"]))
res = dict(module=16, title="Sawteeth: Kadomtsev reconnection and resistive ramp in a 1D cylinder",
           assumptions=dict(R0_m=R0, B0_T=B0, a_eq_m=float(g.a), I_cyl_MA=base["I_cyl_MA"],
                            Te0_keV=TE0, Te_edge_keV=TF, Te_alpha=ALPHA, Zeff=1, lnLambda=17,
                            chi_m2_s=1.0, resistivity="Spitzer parallel, no neoclassical correction"),
           module2_crash=m2crash, steady_state_start_r1_m=base["r1_steady"], cycles=cyc,
           validation=val)
json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1, default=float)
print(json.dumps(m2crash, indent=1, default=float))
print(rows)
