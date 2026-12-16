"""analyze_q95.py : banana-width ratios (neg/pos) at matched Ip and matched q95,
trapped fraction check for the matched-q95 case, fig4 and results_matched_q95.json."""
import os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "out")
L = lambda n: json.load(open(os.path.join(OUT, n)))
BA = {t: L(f"banana_{t}.json") for t in ("pos", "neg", "negq")}
key = lambda r: (r["E_keV"], r["psiN"], r["lam_over_lamc"], r["sign_vpar"])
W = {t: {key(r): r for r in BA[t]["rows"]} for t in BA}
ratios = {}
for cmp_ in ("neg", "negq"):
    out = {}
    for E in (10.0, 100.0):
        for x in (0.1, 0.3, 0.6):
            ks = [k for k in W["pos"] if k[0] == E and k[1] == x]
            rr = np.array([W[cmp_][k]["width_gc_m"] / W["pos"][k]["width_gc_m"] for k in ks])
            bp = W[cmp_][ks[0]]["Bpol_launch"] / W["pos"][ks[0]]["Bpol_launch"]
            out[f"{int(E)}keV_psiN{x}"] = dict(E_keV=E, psiN=x, mean=float(rr.mean()), min=float(rr.min()),
                                               max=float(rr.max()), n=int(rr.size), Bpol_ratio=float(bp),
                                               all_trapped=bool(all(W[cmp_][k]["trapped"] for k in ks)))
    ratios[cmp_] = out
mq = L("match_q95.json")
eqs = {t: np.load(os.path.join(OUT, f"eq_{t}.npz")) for t in ("pos", "neg", "negq")}
res = dict(module="9 (3b) matched-q95 comparison",
           method=dict(Ip_bisection=mq["bisection"], betap=0.65, profiles="Module 2 PolyProfiles power(1,1), power(2,1)", nR=257),
           equilibria={t: dict(Ip_MA=float(eqs[t]["Ip"]) / 1e6, delta=float(eqs[t]["delta"]), q0=float(eqs[t]["q0"]),
                               q95=float(eqs[t]["q95"]), R_axis=float(eqs[t]["R_axis"])) for t in eqs},
           banana_width_ratio_neg_over_pos={"matched_Ip_15MA": ratios["neg"], "matched_q95": ratios["negq"]})
pq = os.path.join(OUT, "trapped_negq_10keV.json")
if os.path.exists(pq):
    T = L(pq)
    res["trapped_negq_10keV"] = dict(n_pitch=T["n_pitch"], pitch_bin=T["pitch_bin"], nsteps=T["nsteps"],
        runtime_s=T["runtime_s"], surfaces=[{k: s[k] for k in ("psiN", "ft_orbit", "ft_local_pred", "ft_fluxsurface_m8",
        "n_undecided", "max_rel_dE")} for s in T["surfaces"]],
        max_abs_orbit_minus_formula=float(max(abs(s["ft_orbit"] - s["ft_local_pred"]) for s in T["surfaces"])))
    T0 = L("trapped_neg_10keV.json")
    res["trapped_neg_15MA_formula_minus_negq_formula"] = [float(a["ft_local_pred"] - b["ft_local_pred"]) for a, b in zip(T0["surfaces"], T["surfaces"])]
json.dump(res, open(os.path.join(OUT, "results_matched_q95.json"), "w"), indent=1)

# ---------------- figure
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "figure.facecolor": "white", "axes.facecolor": "white"})
fig, axs = plt.subplots(2, 1, figsize=(7, 9.5))
ax = axs[0]
sty = {"neg": ("#f47230", "matched Ip (15 MA)"), "negq": ("#257de0", "matched q95 (Ip = %.2f MA)" % (float(eqs["negq"]["Ip"]) / 1e6))}
for c in ("neg", "negq"):
    col, lab = sty[c]
    for E, mk, ls in ((10.0, "o", "-"), (100.0, "s", "--")):
        rs = [ratios[c][f"{int(E)}keV_psiN{x}"] for x in (0.1, 0.3, 0.6)]
        xs = np.array([0.1, 0.3, 0.6]) + (0.008 if E == 100 else -0.008)
        m_ = np.array([r["mean"] for r in rs])
        ax.errorbar(xs, m_, yerr=[m_ - [r["min"] for r in rs], [r["max"] for r in rs] - m_], fmt=mk + ls, color=col,
                    ms=8, lw=2, capsize=4, mec="white", label=f"{lab}, {int(E)} keV")
ax.axhline(1, color="#666666", lw=1)
ax.set_xlabel("ψ_N of launch surface")
ax.set_ylabel("banana width ratio\n(δ = −0.33) / (δ = +0.33)")
ax.set_title("Banana width: negative vs positive triangularity", fontsize=13)
ax.legend(fontsize=10, frameon=False, loc="best")
ax.text(0.01, 0.02, "markers: mean of 6 launches (λ/λc = ±0.3, 0.6, 0.9); bars: min to max",
        transform=ax.transAxes, fontsize=9, color="#555555")
ax = axs[1]
for t, col, ls, lab in (("pos", "#191919", "-", "δ = +0.33, 15 MA"), ("neg", "#f47230", "--", "δ = −0.33, 15 MA"),
                        ("negq", "#257de0", "-", "δ = −0.33, %.2f MA" % (float(eqs["negq"]["Ip"]) / 1e6))):
    e = eqs[t]
    ax.plot(e["xq"], e["q"], ls, color=col, lw=2.2, label=f"{lab}: q0 = {float(e['q0']):.3f}, q95 = {float(e['q95']):.3f}")
ax.axvline(0.95, color="#999999", lw=1, ls=":")
ax.set_xlabel("ψ_N"); ax.set_ylabel("safety factor q")
ax.set_title("q profiles", fontsize=13)
ax.legend(fontsize=10, frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig4_matched_q95.png"), dpi=150, facecolor="white")
print(json.dumps(res["banana_width_ratio_neg_over_pos"], indent=1))
print(json.dumps(res["equilibria"], indent=1))
