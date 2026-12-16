"""make_figs.py : figures for Module 14 from out/study.json."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
R = json.load(open(os.path.join(OUT, "study.json")))
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({"font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11, "legend.fontsize": 9.5,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8,
                     "figure.facecolor": "white", "axes.facecolor": "white", "lines.linewidth": 2})

# ---------------- Figure 1: validation
v = R["validation"]
fig, ax = plt.subplots(3, 1, figsize=(6.4, 10.5))
a = ax[0]
a.plot(v["curve_qc"], v["curve_analytic"], color=C1, label="exact formula (sharp step)")
a.plot(v["curve_numeric_qc"], v["curve_numeric"], "o", ms=8, color=C2, mec="white", mew=1.5,
       label="this solver (step smoothed, width 0.001a)")
a.axhline(0, color=INK2, lw=1)
a.set_ylim(-6, 40)
a.set_xlabel("core safety factor q_c (flat current inside r = 0.5a)")
a.set_ylabel("Δ′ r_s  (2/1, no wall)")
a.set_title("(a) Solver vs exact step-current result")
a.legend(loc="upper left")
a = ax[1]
w = [x["width"] for x in v["width_conv"]]; e = [x["abs_err"] for x in v["width_conv"]]
a.loglog(w, e, "o-", color=C1, ms=8, label="step: |error| vs smoothing width")
ee = [x["eps"] for x in v["eps_conv"]]; de = [x["abs_diff_from_extrap"] for x in v["eps_conv"]]
a.loglog(ee, de, "s--", color=C2, ms=8, label="smooth profile: |Δ′(ε) − extrapolated| vs ε")
a.set_xlabel("length scale (units of a)")
a.set_ylabel("absolute error in Δ′ r_s")
a.set_title("(b) Convergence with smoothing width and ε")
a.legend(loc="upper left")
a = ax[2]
N = np.array([x["N"] for x in v["rk4_conv"]]); D = np.array([x["Dprs"] for x in v["rk4_conv"]])
a.loglog(N, np.abs(D - v["adaptive_eps1e-4"]) + 1e-16, "o-", color=C3, ms=8,
         label="fixed-grid RK4 vs adaptive (ε = 1e-4)")
a.loglog(N, 0.5 * (N / 100.0) ** -4 * abs(D[1] - v["adaptive_eps1e-4"]) * 2, ":", color=INK2, lw=1.5,
         label="slope −4 reference")
a.set_xlabel("grid points per side, N")
a.set_ylabel("|Δ′ r_s(N) − adaptive|")
a.set_title("(c) Grid convergence (Wesson ν = 2, q_a = 3.36)")
a.legend(loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig1_validation.png"), dpi=150)
plt.close(fig)

# ---------------- Figure 2: profiles and Delta' scan
m2 = R["module2"]; P = m2["plot"]
names = [("A_q_preserving", "A: keeps Module 2 q", C1, "-"),
         ("B_current_shape", "B: keeps Module 2 current shape", C2, "--"),
         ("W_wesson_equiv", "W: Wesson ν = 2.84 (same q0, q_a)", C3, "-.")]
fig, ax = plt.subplots(3, 1, figsize=(6.4, 10.5))
a = ax[0]
a.plot(P["data_rho"], P["data_q"], "o", ms=5, color=INK2, label="Module 2 q (mapped)")
for k, lab, c, ls in names:
    a.plot(P["r"], P[k + "_q"], ls, color=c, label=lab)
for qs in (1.5, 2.0):
    a.axhline(qs, color=INK2, lw=0.8, ls=":")
a.set_xlabel("r / a (area-equivalent radius)"); a.set_ylabel("q")
a.set_title("(a) Cylindrical q profiles"); a.legend(loc="upper left")
a = ax[1]
for k, lab, c, ls in names:
    J = np.array(P[k + "_J"]); a.plot(P["r"], J / J[0], ls, color=c, label=lab.split(":")[0])
a.axhline(0, color=INK2, lw=1)
a.set_xlabel("r / a"); a.set_ylabel("j(r) / j(0)")
a.set_title("(b) Implied current profiles"); a.legend(loc="lower left")
a = ax[2]
rows = R["wesson_scan"]["3.36"]
q0 = np.array([r["q0"] for r in rows])
for key, lab, c, ls in [("21_nowall", "2/1, no wall", C1, "-"), ("21_wall1.0", "2/1, wall at a", C1, "--"),
                        ("32_nowall", "3/2, no wall", C2, "-"), ("32_wall1.0", "3/2, wall at a", C2, "--")]:
    y = np.array([np.nan if r[key] is None else r[key]["Dprs"] for r in rows])
    a.plot(q0, y, ls, color=c, label=lab)
mk = {"A_q_preserving": "o", "B_current_shape": "s", "W_wesson_equiv": "^"}
for k, lab, c, ls in names:
    for mn, cc in (("21", C1), ("32", C2)):
        a.plot(m2[k]["info"]["q0"], m2[k][f"{mn}_nowall"]["Dprs"], mk[k], ms=9, color=cc, mec=INK, mew=1.2)
a.plot([], [], "o", color="white", mec=INK, label="Module 2: A (o), B (□), W (△)")
a.axhline(0, color=INK2, lw=1)
a.set_ylim(-6, 19)
a.set_xlabel("q0  (Wesson family, q_a = 3.36; lower q0 = more peaked current)")
a.set_ylabel("Δ′ r_s")
a.set_title("(c) Tearing drive vs current peaking")
a.legend(loc="upper left", ncol=2, fontsize=8.5)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_delta_prime_scan.png"), dpi=150)
plt.close(fig)

# ---------------- Figure 3: island saturation
isl = R["island"]["cases"]
fig, ax = plt.subplots(2, 1, figsize=(6.4, 8.2))
a = ax[0]
for k, lab, c, ls in names:
    cs = isl[k + "|nowall"]
    wa = np.array(cs["w_over_a"])
    a.plot(wa, cs["Dprs_w"], ls, color=c, label=lab.split(":")[0] + " computed Δ′(w)")
    wl = np.linspace(0, cs["wsat_over_a_linear"], 20)
    a.plot(wl, cs["Dprs0"] - cs["alpha_n"] * wl, ":", color=c, lw=1.5)
    a.plot([cs["wsat_over_a_linear"]], [0], "o", color=c, ms=8, mec="white", mew=1.5)
a.plot([], [], ":", color=INK2, label="linear model Δ′(0) − αw (dots: w_sat)")
a.axhline(0, color=INK2, lw=1)
a.set_ylim(-4, 11)
a.set_xlabel("island width w / a"); a.set_ylabel("Δ′(w) r_s  (2/1, no wall)")
a.set_title("(a) Δ′ falls as the island grows"); a.legend(loc="upper right", fontsize=8.5)
a = ax[1]
for k, lab, c, ls in names:
    for tag, lls in (("nowall", "-"), ("wall1.0", "--")):
        cs = isl[f"{k}|{tag}"]
        tt = np.linspace(0, 100, 400)   # closed form of the linear model, w(0) = 1 mm
        ws_ = cs["wsat_cm_linear"]; wt = ws_ - (ws_ - 0.1) * np.exp(-tt / cs["tau_s"])
        a.plot(tt, wt, lls, color=c,
               label=f"{lab.split(':')[0]}, {'no wall' if tag == 'nowall' else 'wall at a'}: "
                     f"{cs['wsat_cm_linear']:.0f} cm")
a.set_xlim(0, 100)
a.set_xlabel("time (s)  [Te = 5 keV assumed at q = 2]"); a.set_ylabel("2/1 island width (cm)")
a.set_title("(b) Rutherford growth to saturation (ESTIMATE)")
a.legend(loc="lower right", fontsize=8.5, ncol=1)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig3_island_saturation.png"), dpi=150)
plt.close(fig)
print("figs done")
