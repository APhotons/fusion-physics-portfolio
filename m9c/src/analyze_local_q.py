"""analyze_local_q.py : banana-width ratios (neg/pos) under three matching rules
(same Ip = 15 MA, same q95, same local q on the launch surface), first-order estimates
2 m |v_par| / (e B_pol) at the outboard launch point, fig5 and results_matched_local_q.json."""
import os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "out")
L = lambda n: json.load(open(os.path.join(OUT, n)))
XS = (0.1, 0.3, 0.6)
key = lambda r: (r["E_keV"], r["psiN"], r["lam_over_lamc"], r["sign_vpar"])
rows = {t: {key(r): r for r in L(f"banana_{t}.json")["rows"]} for t in ("pos", "neg", "negq")}
loc = {}
for x in XS:
    t = "negl%02d" % int(round(x * 10))
    for r in L(f"banana_{t}.json")["rows"]:
        loc[key(r)] = r
rows["negl"] = loc
ml = L("match_local_q.json"); mq = L("match_q95.json")
eqs = {t: np.load(os.path.join(OUT, f"eq_{t}.npz")) for t in ("pos", "neg", "negq", "negl01", "negl03", "negl06")}
qat = lambda e, x: float(np.interp(x, e["xq"], e["q"]))

rules = {"same_Ip_15MA": "neg", "same_q95": "negq", "same_local_q": "negl"}
ratios = {}
for rule, c in rules.items():
    out = {}
    for E in (10.0, 100.0):
        for x in XS:
            ks = [k for k in rows["pos"] if k[0] == E and k[1] == x]
            rr = np.array([rows[c][k]["width_gc_m"] / rows["pos"][k]["width_gc_m"] for k in ks])
            r1 = np.array([rows[c][k]["width_first_order_m"] / rows["pos"][k]["width_first_order_m"] for k in ks])
            bp_c = rows[c][ks[0]]["Bpol_launch"]; bp_p = rows["pos"][ks[0]]["Bpol_launch"]
            vr = np.array([abs(rows[c][k]["lam"]) / abs(rows["pos"][k]["lam"]) for k in ks])
            out[f"{int(E)}keV_psiN{x}"] = dict(
                E_keV=E, psiN=x, n=int(rr.size), mean=float(rr.mean()), min=float(rr.min()), max=float(rr.max()),
                first_order_ratio_mean=float(r1.mean()), Bpol_launch_neg_T=bp_c, Bpol_launch_pos_T=bp_p,
                Bpol_ratio_neg_over_pos=bp_c / bp_p, vpar_ratio_neg_over_pos=float(vr.mean()),
                all_trapped=bool(all(rows[c][k]["trapped"] for k in ks)),
                gc_over_first_order_neg_mean=float(np.mean([rows[c][k]["ratio_gc_to_first_order"] for k in ks])),
                gc_over_first_order_pos_mean=float(np.mean([rows["pos"][k]["ratio_gc_to_first_order"] for k in ks])),
                max_rel_dE=float(max(rows[c][k]["max_rel_dE"] for k in ks)))
    ratios[rule] = out

eqinfo = {}
for t, e in eqs.items():
    eqinfo[t] = dict(Ip_MA=float(e["Ip"]) / 1e6, delta=float(e["delta"]), q0=float(e["q0"]), q95=float(e["q95"]),
                     q_at_launch_surfaces={str(x): qat(e, x) for x in XS})
res = dict(module="9 (3c) matched local q comparison",
           method=dict(rule="for each launch psiN, Ip of the delta=-0.33 case bisected so q(psiN) equals the delta=+0.33 15 MA value to < 0.1 %",
                       betap=0.65, profiles="Module 2 PolyProfiles power(1,1), power(2,1)", nR=257,
                       launches="outboard midplane, lambda/lambda_c = +-0.3, 0.6, 0.9, 10 and 100 keV deuterons, guiding center RK4, 8000 steps of 0.2 m",
                       first_order_estimate="2 m |v_par| / (e B_pol) at the outboard launch point"),
           matching=dict(local_q={k: {kk: vv for kk, vv in v.items() if kk != "bisection"} for k, v in ml["cases"].items()},
                         local_q_bisection={k: v["bisection"] for k, v in ml["cases"].items()},
                         q95=mq["final"]),
           equilibria=eqinfo,
           banana_width_ratio_neg_over_pos=ratios)
json.dump(res, open(os.path.join(OUT, "results_matched_local_q.json"), "w"), indent=1)

# ---------------- figure
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "figure.facecolor": "white", "axes.facecolor": "white"})
fig, ax = plt.subplots(figsize=(7, 6.2))
sty = {"same_Ip_15MA": ("#f47230", "o", "same Ip (15 MA)", -0.012),
       "same_q95": ("#257de0", "s", "same q95 (12.63 MA)", 0.0),
       "same_local_q": ("#2a9d4b", "D", "same local q (14.48 to 15.21 MA)", 0.012)}
for rule, (col, mk, lab, dx) in sty.items():
    # average the two energies (mean of all 12 launches per surface); bars span min to max
    m_, lo_, hi_, fo_ = [], [], [], []
    for x in XS:
        a, b = ratios[rule][f"10keV_psiN{x}"], ratios[rule][f"100keV_psiN{x}"]
        m_.append(0.5 * (a["mean"] + b["mean"])); lo_.append(min(a["min"], b["min"])); hi_.append(max(a["max"], b["max"]))
        fo_.append(0.5 * (a["first_order_ratio_mean"] + b["first_order_ratio_mean"]))
    xs = np.array(XS) + dx
    m_ = np.array(m_)
    ax.errorbar(xs, m_, yerr=[m_ - lo_, np.array(hi_) - m_], fmt=mk + "-", color=col, ms=9, lw=2.2, capsize=4,
                mec="white", label=lab)
    ax.plot(xs, fo_, mk, color=col, ms=13, mfc="none", mew=1.8)
ax.axhline(1, color="#666666", lw=1)
ax.set_xlabel("ψ_N of launch surface")
ax.set_ylabel("banana width ratio  (δ = −0.33) / (δ = +0.33)")
ax.set_title("Banana width ratio under three matching rules", fontsize=14)
ax.set_xticks(XS)
ax.plot([], [], "o", color="#555555", ms=12, mfc="none", mew=1.8, label="open: first-order 2m|v∥|/(e B_pol)")
ax.legend(fontsize=10, frameon=False, loc="upper right", ncol=1)
ax.text(0.45, 0.955, "local-q points: a separate equilibrium per surface", fontsize=9, color="#2a9d4b", ha="center")
ax.text(0.01, 0.01, "filled: guiding-center orbits, mean of 12 launches (λ/λc = ±0.3, 0.6, 0.9; 10 and 100 keV),\n"
        "bars min to max; open: first-order estimate at the outboard launch point",
        transform=ax.transAxes, fontsize=8.5, color="#555555")
lo_all = min(min(r["min"] for r in ratios[k].values()) for k in ratios)
hi_all = max(max(r["max"] for r in ratios[k].values()) for k in ratios)
ax.set_ylim(min(0.8, lo_all - 0.03), hi_all + 0.12)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig5_matched_local_q.png"), dpi=150, facecolor="white")
for rule in ratios:
    for k, v in ratios[rule].items():
        print(rule, k, "gc %.3f [%.3f,%.3f]  fo %.3f  Bpol %.3f  vpar %.3f" % (v["mean"], v["min"], v["max"],
              v["first_order_ratio_mean"], v["Bpol_ratio_neg_over_pos"], v["vpar_ratio_neg_over_pos"]))
