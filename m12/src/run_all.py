"""Module 12 driver: operating point, Q(P_aux, H98) scan, SPARC benchmark, sensitivities,
validation, figures, results.json."""
from pathlib import Path as _PortfolioPath
import json, sys, time, copy
import numpy as np
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[2] / 'm12/src'))
import geometry, transport as T, validate
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = str(_PortfolioPath(__file__).resolve().parents[2] / 'm12/out')
t0 = time.time()
geo = geometry.build()

# published SPARC V2 values, Creely et al. (2020) J. Plasma Phys. 86, 865860502, Table 2 (full-field H-mode)
PUB = dict(Q=11.0, Pfus_MW=140.0, P_RF_MW=11.1, P_ohm_MW=1.7, P_aux_max_MW=25.0, tauE_s=0.77, beta_N=1.0,
           Te_avg_keV=7.3, ne_avg_1e20=3.1, fG=0.37, nu_T=2.5, H98=1.0, Zeff=1.5, R0=1.85, a=0.57,
           kappa_a=1.75, Pfus_density=7.0)

KEYS = ["Q", "Q_in", "Pfus_MW", "Palpha_MW", "Paux_MW", "Pohm_MW", "Prad_MW", "Pbrem_MW", "Pei_MW", "Ploss_MW",
        "Pedge_flux_MW", "W_MJ", "tauE_s", "tau98_H1_s", "H98_achieved", "chi_e_mid", "ne0", "ne_avg", "nbar",
        "fG_line", "Te0", "Ti0", "Te_avg", "Ti_avg", "Te_nw", "Ti_nw", "nu_T", "nu_ne", "beta_N", "beta_t",
        "Pfus_density", "balance_err", "fi_alpha_avg", "iters"]
sel = lambda r: {k: float(r[k]) for k in KEYS}

# 1. operating point(s) on design v32
op25, prof25 = T.solve(geo, Paux=25e6, H98=1.0)
op11, prof11 = T.solve(geo, Paux=11.1e6, H98=1.0)

# 2. scan
H_list = [0.8, 0.9, 1.0, 1.1, 1.2]
P_list = [5, 7.5, 10, 11.1, 12.5, 15, 17.5, 20, 25, 30, 35, 40]
scan = {}
for H in H_list:
    rows = []
    for P in P_list:
        r, _ = T.solve(geo, Paux=P * 1e6, H98=H)
        rows.append(dict(Paux_MW=P, Q=r["Q"], Pfus_MW=r["Pfus_MW"], beta_N=r["beta_N"], tauE_s=r["tauE_s"],
                         Te_avg=r["Te_avg"], nu_T=r["nu_T"], balance_err=r["balance_err"]))
    scan[str(H)] = rows
print("scan done", time.time() - t0, flush=True)

# 3. benchmark: same model on SPARC V2 published parameters (geometry scaled from v32 shape)
def scaled_geo(g, R0, a, kappa_a):
    h = copy.deepcopy(g)
    Vs = (R0 / g["R0"]) * (a / g["a"])**2 * (kappa_a / g["kappa_a"])
    h["Vtot"] = g["Vtot"] * Vs; h["Vp"] = g["Vp"] * Vs
    h["G"] = g["G"] * Vs * (g["a"] / a)**2
    h["Ap"] = g["Ap"] * (a / g["a"])**2 * (kappa_a / g["kappa_a"]); h["Atot"] = g["Atot"] * (a / g["a"])**2 * (kappa_a / g["kappa_a"])
    h["R0"], h["a"], h["kappa_a"] = R0, a, kappa_a
    return h

gS = scaled_geo(geo, PUB["R0"], PUB["a"], PUB["kappa_a"])
# choose fG so that the volume-averaged density equals the published 3.1e20
r0, _ = T.solve(gS, Paux=11.1e6, fG=0.37)
fG_S = 0.37 * 3.1e20 / r0["ne_avg"]
bench11, benchprof = T.solve(gS, Paux=11.1e6, fG=fG_S)
bench25, _ = T.solve(gS, Paux=25e6, fG=fG_S)
# also v32 at the same volume-averaged density 3.1e20
rr, _ = T.solve(geo, Paux=11.1e6, fG=0.37)
fG_v = 0.37 * 3.1e20 / rr["ne_avg"]
v32_n31, _ = T.solve(geo, Paux=11.1e6, fG=fG_v)
print("bench done", time.time() - t0, flush=True)

# 4. sensitivities at P_aux = 25 MW, H98 = 1
sens_defs = {
    "baseline": {},
    "radiation = bremsstrahlung only (rad_mult 1)": dict(rad_mult=1.0),
    "no edge transport barrier (ped_factor 1)": dict(ped_factor=1.0),
    "stronger barrier (ped_factor 0.05)": dict(ped_factor=0.05),
    "chi_i = 0.5 chi_e": dict(chi_i_over_e=0.5),
    "chi_i = 2 chi_e": dict(chi_i_over_e=2.0),
    "ICRF 30% to electrons": dict(aux_fe=0.3),
    "ICRF broad deposition (width 0.5)": dict(aux_w=0.5),
    "T_edge = 0.5 keV": dict(T_edge=0.5),
    "flat-ish chi (core c = 0)": dict(chi_core_c=0.0),
    "fG = 0.5": dict(fG=0.5),
}
sens = {}
for name, kw in sens_defs.items():
    r, _ = T.solve(geo, Paux=25e6, H98=1.0, **kw)
    sens[name] = dict(Q=r["Q"], Pfus_MW=r["Pfus_MW"], nu_T=r["nu_T"], beta_N=r["beta_N"], Te0=r["Te0"],
                      Ti0=r["Ti0"])
print("sens done", time.time() - t0, flush=True)

from scipy.optimize import brentq
def H_needed(g, Qt, P, **kw):
    return brentq(lambda H: T.solve(g, Paux=P, H98=H, **kw)[0]["Q"] - Qt, 0.7, 2.0, xtol=1e-4)
Hreq = dict(v32_Q11_at_11p1MW=H_needed(geo, 11.0, 11.1e6), v32_Q11_at_25MW=H_needed(geo, 11.0, 25e6),
            bench_Q11_at_11p1MW=H_needed(gS, 11.0, 11.1e6, fG=fG_S))
print("Hreq", Hreq, flush=True)
val = validate.run()
json.dump(val, open(f"{OUT}/validation.json", "w"), indent=1, default=float)

# grid convergence of the operating point itself
gconv = {}
for n in (101, 201, 401):
    g2 = geometry.build(nrho=n)
    r, _ = T.solve(g2, Paux=25e6, H98=1.0)
    gconv[n] = dict(Q=r["Q"], Pfus_MW=r["Pfus_MW"])

results = dict(
    module="M12 1D transport and power balance, design v32",
    geometry=dict(Vtot_m3=geo["Vtot"], A_m2=geo["Atot"], kappa_a=geo["kappa_a"], R_geo=geo["R0"], a=geo["a"],
                  kappa=geo["kappa"], delta=geo["delta"], B0=geo["B0"], Ip_MA=geo["Ip"] / 1e6,
                  source="TokaMaker equilibrium m10/tm_run/sparc_v32_tokamaker.npz"),
    assumptions={k: v for k, v in T.DEFAULTS.items() if not callable(v)},
    operating_point_25MW=sel(op25), operating_point_11p1MW=sel(op11),
    scan=scan, benchmark_SPARC_params_11p1MW=sel(bench11), benchmark_SPARC_params_25MW=sel(bench25),
    benchmark_fG=fG_S, v32_at_ne3p1_11p1MW=sel(v32_n31), v32_fG_for_ne3p1=fG_v,
    published_SPARC_Creely2020_Table2=PUB, H98_required_for_Q11=Hreq, sensitivities_25MW=sens, grid_convergence=gconv,
    validation=val, runtime_s=time.time() - t0)
json.dump(results, open(f"{OUT}/results.json", "w"), indent=1, default=float)
np.savez(f"{OUT}/profiles_op25.npz", **{k: np.asarray(v) for k, v in prof25.items()})

# ---------------- figures ----------------
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8, "axes.edgecolor": "#666666"})
C1, C2, C3, C4, C5 = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
INK, MUTE = "#191919", "#666666"
rho = prof25["rho"]

# Fig 1: profiles at the operating point
fig, ax = plt.subplots(3, 1, figsize=(6.4, 10.2), sharex=True)
ax[0].plot(rho, prof25["Te"], color=C1, lw=2, label="electrons $T_e$")
ax[0].plot(rho, prof25["Ti"], color=C2, lw=2, ls="--", label="ions $T_i$")
ax[0].set_ylabel("temperature (keV)"); ax[0].legend(frameon=False, loc="upper right")
ax[0].set_title(f"Design v32 at P$_{{aux}}$ = 25 MW, H98 = 1:  Q = {op25['Q']:.2f}, P$_{{fus}}$ = {op25['Pfus_MW']:.0f} MW",
                fontsize=11, loc="left", color=INK)
ax[1].plot(rho, prof25["ne"] / 1e20, color=C1, lw=2, label="electrons $n_e$")
ax[1].plot(rho, prof25["nDT"] / 1e20, color=C3, lw=2, ls="--", label="D+T fuel")
ax[1].set_ylabel("density (10$^{20}$ m$^{-3}$)"); ax[1].legend(frameon=False, loc="upper right"); ax[1].set_ylim(0, None)
ax[2].plot(rho, prof25["palpha"] / 1e6, color=C5, lw=2, label="alpha heating")
ax[2].plot(rho, prof25["paux"] / 1e6, color=C4, lw=2, label="ICRF (25 MW)")
ax[2].plot(rho, prof25["prad"] / 1e6, color=MUTE, lw=2, ls=":", label="radiation (2.25 x brems)")
ax[2].plot(rho, prof25["poh"] / 1e6, color=C3, lw=1.5, ls="-.", label="ohmic")
ax[2].set_ylabel("power density (MW m$^{-3}$)"); ax[2].set_xlabel(r"radius $\rho = \sqrt{V/V_{tot}}$")
ax[2].legend(frameon=False, loc="upper right", fontsize=10)
axc = ax[2].inset_axes([0.60, 0.17, 0.36, 0.30])
axc.plot(rho, prof25["chie"], color=INK, lw=1.5); axc.set_title(r"$\chi_e=\chi_i$ (m$^2$/s)", fontsize=9)
axc.tick_params(labelsize=8); axc.grid(False)
fig.tight_layout(); fig.savefig(f"{OUT}/fig1_profiles.png", dpi=150); plt.close(fig)

# Fig 2: Q and P_fus vs P_aux for each H98 (sequential blue ramp, light to dark)
ramp = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]
fig, ax = plt.subplots(2, 1, figsize=(6.4, 9.0), sharex=True)
for H, c in zip(H_list, ramp):
    rows = scan[str(H)]; P = [r["Paux_MW"] for r in rows]
    ax[0].plot(P, [r["Q"] for r in rows], color=c, lw=2, marker="o", ms=4)
    ax[1].plot(P, [r["Pfus_MW"] for r in rows], color=c, lw=2, marker="o", ms=4)
    ax[0].annotate(f"H98 {H}", (P[-1], rows[-1]["Q"]), xytext=(6, 0), textcoords="offset points",
                   fontsize=9, color=INK, va="center")
for a_ in ax:
    a_.axvline(25, color=MUTE, lw=1, ls="--"); a_.axvline(11.1, color=MUTE, lw=1, ls=":")
ax[0].scatter([11.1], [PUB["Q"]], marker="*", s=180, color=C2, zorder=5, edgecolor="white", linewidth=1.5)
ax[0].annotate("SPARC published\n(Creely 2020)", (11.1, 11), xytext=(14, 12.5), fontsize=9, color=INK,
               arrowprops=dict(arrowstyle="-", color=MUTE))
ax[1].scatter([11.1], [PUB["Pfus_MW"]], marker="*", s=180, color=C2, zorder=5, edgecolor="white", linewidth=1.5)
ax[0].set_ylabel("fusion gain Q = P$_{fus}$/P$_{aux}$"); ax[0].set_yscale("log")
ax[0].set_yticks([1, 2, 5, 10, 20, 50]); ax[0].set_yticklabels(["1", "2", "5", "10", "20", "50"])
ax[0].set_xlim(3, 46)
ax[1].set_ylabel("fusion power (MW)"); ax[1].set_xlabel("ICRF power P$_{aux}$ (MW)")
ax[0].text(25.4, ax[0].get_ylim()[1] * 0.8, "25 MW\n(max ICRF)", fontsize=9, color=MUTE, va="top")
ax[0].text(11.4, ax[0].get_ylim()[0] * 1.15, "11.1 MW\n(published\noperating point)", fontsize=8.5, color=MUTE)
ax[0].set_title("Design v32: gain falls as heating rises; confinement sets the level", fontsize=11, loc="left", color=INK)
fig.tight_layout(); fig.savefig(f"{OUT}/fig2_Q_vs_Paux.png", dpi=150); plt.close(fig)

# Fig 3: comparison with published SPARC (ratio to published value, numbers printed)
items = [("Q", "Q", "{:.1f}"), ("P$_{fus}$ (MW)", "Pfus_MW", "{:.0f}"), ("$\\beta_N$", "beta_N", "{:.2f}"),
         ("$\\tau_E$ (s)", "tauE_s", "{:.2f}"), ("<T$_e$> (keV)", "Te_avg", "{:.1f}"),
         ("<n$_e$> (10$^{20}$)", "ne_avg", "{:.2f}")]
pubv = [PUB["Q"], PUB["Pfus_MW"], PUB["beta_N"], PUB["tauE_s"], PUB["Te_avg_keV"], PUB["ne_avg_1e20"]]
cases = [("v32, 11.1 MW", op11, C1), ("v32, 25 MW", op25, C3), ("model on SPARC params, 11.1 MW", bench11, C2)]
fig, ax = plt.subplots(figsize=(6.4, 9.2))
nI, nC = len(items), len(cases)
bh = 0.24
for j, (lab, r, c) in enumerate(cases):
    for i, (nm, k, fmt) in enumerate(items):
        v = r[k] / 1e20 if k == "ne_avg" else r[k]
        y = i * (nC + 1) * bh + j * bh
        ax.barh(y, v / pubv[i], height=bh - 0.03, color=c, label=lab if i == 0 else None)
        ax.text(v / pubv[i] + 0.02, y, fmt.format(v), va="center", fontsize=9, color=INK)
ax.axvline(1.0, color=INK, lw=1.2)
ax.set_yticks([i * (nC + 1) * bh + bh for i in range(nI)])
ax.set_yticklabels([f"{nm}\npublished {fmt.format(p)}" for (nm, k, fmt), p in zip(items, pubv)], fontsize=10)
ax.invert_yaxis(); ax.set_xlabel("ratio to published SPARC value (Creely et al. 2020, Table 2)")
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.4, -0.08), ncol=1, fontsize=9.5)
ax.set_xlim(0, max(1.6, ax.get_xlim()[1] + 0.15)); ax.grid(axis="y", visible=False)
ax.set_title("Prediction vs published SPARC design", fontsize=11, loc="left", color=INK)
fig.tight_layout(); fig.savefig(f"{OUT}/fig3_vs_published.png", dpi=150); plt.close(fig)
print("all done", time.time() - t0)
for nm, r in (("op25", op25), ("op11", op11), ("bench11", bench11), ("bench25", bench25), ("v32_n31", v32_n31)):
    print(nm, {k: round(float(r[k]), 3) for k in ["Q", "Q_in", "Pfus_MW", "beta_N", "tauE_s", "Te_avg", "Ti_avg", "ne_avg", "nu_T", "Pohm_MW", "Prad_MW", "balance_err", "fG_line"]})
print("fG bench", fG_S, "fG v32 n3.1", fG_v)
for H in H_list:
    print(H, [(r["Paux_MW"], round(r["Q"], 2), round(r["Pfus_MW"], 1)) for r in scan[str(H)]])
print(json.dumps(sens, indent=0, default=float))
print(gconv)
