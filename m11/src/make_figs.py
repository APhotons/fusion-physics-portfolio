"""Figures and results.json for Module 11."""
import glob, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import collide as c, theory, orbits as ob

OUT = "../out"; RUNS = "../runs"
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
                     "grid.color": GRID, "figure.facecolor": "white", "axes.facecolor": "white",
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2})

tok = c.TOK
Om = c.QC * tok.B0 / c.M


def load_set(E, tag):
    v = ob.speed_from_energy(E * ob.KEV, c.M)
    th, Db, Dps = theory.asymptotes(tok, 0.25, v, Om)
    files = [f for f in glob.glob(f"{RUNS}/nustar_*.json") if (tag in f if tag else "_E" not in f)]
    pts = sorted([json.load(open(f)) for f in files], key=lambda d: d["nustar"])
    ns = np.array([p["nustar"] for p in pts])
    Ds = np.array([p["D_rstar"] for p in pts]); eDs = np.array([p["D_rstar_err"] for p in pts])
    Dr = np.array([p["D_r"] for p in pts]); eDr = np.array([p["D_r_err"] for p in pts])
    slope = np.gradient(np.log10(Ds), np.log10(ns)) if len(ns) > 2 else np.zeros(len(ns))
    return dict(E=E, v=v, th=th, Db=Db, Dps=Dps, Dp=th["Dp"], pts=pts, ns=ns, Ds=Ds, eDs=eDs,
                Dr=Dr, eDr=eDr, slope=slope)


S1 = load_set(1.0, "")
S2 = load_set(0.01, "_E0.01keV")
th, Db, Dps, Dp = S1["th"], S1["Db"], S1["Dps"], S1["Dp"]
pts, ns, Ds, eDs, Dr, eDr, slope = (S1[k] for k in ("pts", "ns", "Ds", "eDs", "Dr", "eDr", "slope"))

# ---------- fig 1: validation
V = np.load(f"{OUT}/validation_lorentz.npz"); val = json.load(open(f"{OUT}/validation.json"))
fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=150)
t = V["t"]
ax.fill_between(t, V["m1"] - 2 * V["s1"], V["m1"] + 2 * V["s1"], color=C1, alpha=0.25, lw=0)
ax.plot(t, V["th1"], color=INK, lw=1.2, ls="--")
ax.plot(t, V["m1"], color=C1)
ax.fill_between(t, V["m2"] - 2 * V["s2"], V["m2"] + 2 * V["s2"], color=C2, alpha=0.25, lw=0)
ax.plot(t, V["th2"], color=INK, lw=1.2, ls="--")
ax.plot(t, V["m2"], color=C2)
ax.axhline(1 / 3, color=INK2, lw=0.8, ls=":")
ax.text(2.2, 0.17, r"$\langle\lambda\rangle$ vs $\lambda_0 e^{-\nu t}$", color=INK)
ax.text(2.2, 0.39, r"$\langle\lambda^2\rangle \to 1/3$", color=INK)
ax.set_xlabel(r"time $\nu t$"); ax.set_ylabel("pitch moment")
ax.set_title("Lorentz operator check, no field motion\n20,000 markers, dashed = exact, band = 2 s.e.", fontsize=12, color=INK)
fig.tight_layout(); fig.savefig(f"{OUT}/fig1_operator_validation.png"); plt.close(fig)

# ---------- fig 2: variance growth for selected nu*
fig, ax = plt.subplots(figsize=(6.4, 4.6), dpi=150)
sel = [x for x in (0.01, 1, 100) if x in ns]
cols = [C1, C2, C3]
for x, col in zip(sel, cols):
    d = np.load(f"{RUNS}/nustar_{x:g}.npz"); p = pts[list(ns).index(x)]
    tt = d["t"]; nu = p["nu"]
    var_s = (d["rstar"] - d["rstar"][0]).var(axis=1) * 1e6
    var_r = (d["r"] - d["r"][0]).var(axis=1) * 1e6
    ax.plot(nu * tt[1:], var_s[1:], color=col)
    ax.plot(nu * tt[1:], var_r[1:], color=col, lw=1, alpha=0.6, ls="--")
    off = {0.01: 1.6, 1: 0.6}.get(x, 1.0)
    ax.text(nu * tt[-1], var_s[-1] * off, f"  $\\nu^*$={x:g}", color=INK, va="center", fontsize=11)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel(r"time $\nu t$ (collision times)"); ax.set_ylabel(r"radial variance (mm$^2$)")
ax.set_title("Spread of 2,000 1 keV ions from r/a = 0.5\nsolid: canonical radius r*, dashed: geometric r", fontsize=12, color=INK)
ax.set_xlim(right=ax.get_xlim()[1] * 8)
fig.tight_layout(); fig.savefig(f"{OUT}/fig2_variance_growth.png"); plt.close(fig)

# ---------- fig 3: D / D_plateau vs nu*
fig, ax = plt.subplots(figsize=(6.6, 5.0), dpi=150)
xx = np.logspace(-2.3, 3, 200)
ax.plot(xx, Db(xx) / Dp, color=INK2, lw=1.2, ls="--")
ax.plot(xx, Dps(xx) / Dp, color=INK2, lw=1.2, ls="-.")
ax.axhline(1.0, color=INK2, lw=1.2, ls=":")
ax.errorbar(ns, Ds / Dp, yerr=2 * eDs / Dp, fmt="o", ms=8, color=C1, mec="white", mew=1.5, capsize=0, lw=1.5,
            label=r"1 keV, $\rho/a$ = %.1e" % (th["rho"] / tok.a))
if len(S2["ns"]):
    ax.errorbar(S2["ns"], S2["Ds"] / S2["Dp"], yerr=2 * S2["eDs"] / S2["Dp"], fmt="s", ms=6, color=C2, mfc="white",
                mew=1.5, capsize=0, lw=1.2, label=r"10 eV, $\rho/a$ = %.1e" % (S2["th"]["rho"] / tok.a))
ax.axvline(1.0, color=GRID, lw=6, zorder=0); ax.axvline(th["eps_m15"], color=GRID, lw=6, zorder=0)
ax.text(1.05, 0.012, r"$\nu^*=1$", color=INK2, fontsize=10)
ax.text(th["eps_m15"] * 1.05, 0.012, r"$\epsilon^{-3/2}$", color=INK2, fontsize=10)
ax.text(0.006, 0.035, "banana\n" + r"$\propto \nu q^2\rho^2/\epsilon^{3/2}$", color=INK2, fontsize=10)
ax.text(0.03, 1.25, "plateau", color=INK2, fontsize=10)
ax.text(150, 3, "Pfirsch-\nSchluter\n" + r"$\propto \nu q^2\rho^2$", color=INK2, fontsize=10)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.008, 200); ax.set_xlim(0.004, 1500)
ax.set_xlabel(r"collisionality $\nu^* = \nu q R / (\epsilon^{3/2} v)$")
ax.set_ylabel(r"$D \,/\, D_{\rm plateau}$")
ax.set_title("Measured ion diffusion vs collisionality\nD+ at r/a = 0.5, Lorentz collisions; gray lines = theory", fontsize=12, color=INK)
ax.legend(loc="upper left", frameon=False, fontsize=10)
fig.tight_layout(); fig.savefig(f"{OUT}/fig3_D_vs_nustar.png"); plt.close(fig)

def half_slope_crossings(S):
    """nu* where the local log-log slope of measured D crosses 0.5 (log-linear interpolation)."""
    x, y = np.log10(S["ns"]), S["slope"]
    out = []
    for i in range(len(x) - 1):
        if (y[i] - 0.5) * (y[i + 1] - 0.5) < 0:
            f = (0.5 - y[i]) / (y[i + 1] - y[i])
            out.append(float(10 ** (x[i] + f * (x[i + 1] - x[i]))))
    j = int(np.argmin(y))
    return dict(slope_half_crossings_nustar=out, min_slope=float(y[j]), min_slope_at_nustar=float(S["ns"][j]))


def scan_rows(S):
    return [dict(p, D_rstar_over_Dp=p["D_rstar"] / S["Dp"], D_r_over_Dp=p["D_r"] / S["Dp"],
                 Db_theory_over_Dp=float(S["Db"](p["nustar"]) / S["Dp"]),
                 Dps_theory_over_Dp=float(S["Dps"](p["nustar"]) / S["Dp"]),
                 local_loglog_slope=float(sl)) for p, sl in zip(S["pts"], S["slope"])]


res = dict(module="M11 collisions and neoclassical transport",
           setup=dict(R0=tok.R0, a=tok.a, B0=tok.B0, q0=tok.q0, qa=tok.qa, species="deuteron",
                      r0=0.25, operator="Lorentz pitch-angle (Boozer & Kuo-Petravic 1981)",
                      launch="2000 ions, uniform poloidal angle, isotropic pitch, one surface",
                      D_definition="0.5 x slope of Var(r* - r*0) over the last two thirds of each run"),
           theory_1keV={k: float(v_) for k, v_ in S1["th"].items()},
           theory_10eV={k: float(v_) for k, v_ in S2["th"].items()},
           validation=val, slope_breaks_1keV=half_slope_crossings(S1), slope_breaks_10eV=half_slope_crossings(S2),
           scan_1keV=scan_rows(S1), scan_10eV=scan_rows(S2))
json.dump(res, open(f"{OUT}/results.json", "w"), indent=1)
for S in (S1, S2):
    print("E =", S["E"], "keV", half_slope_crossings(S))
    for p, sl in zip(S["pts"], S["slope"]):
        print(f"nu*={p['nustar']:8.3g}  D*/Dp={p['D_rstar']/S['Dp']:7.4f} +- {p['D_rstar_err']/S['Dp']:.4f}  Dr/Dp={p['D_r']/S['Dp']:7.4f}  "
              f"Db/Dp={S['Db'](p['nustar'])/S['Dp']:7.4f} Dps/Dp={S['Dps'](p['nustar'])/S['Dp']:7.4f} slope={sl:5.2f} "
              f"spread={p.get('rms_spread_end', float('nan'))*100:5.2f}cm wall={p['wall_s']:.0f}s")
