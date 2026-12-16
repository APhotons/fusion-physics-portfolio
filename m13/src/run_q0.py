"""run_q0.py : Module 13b. Re-solve the Module 2 ITER-like equilibrium (Ip 15 MA, beta_p 0.65,
same p' ~ (1 - psiN)) with a broadened (slightly hollow) current: FF' ~ (psiN^2 - H)(1 - psiN^4),
H = 0.1, so q0 > 1. Baseline Mercier + s-alpha (direct shooting), then a beta_p scan and
bisection for the first s-alpha crossing (midplane r and r_eq) and Mercier onset.
Usage: python run_q0.py pos|neg [H].  Writes out/q0_<tag>_H<H>.json and profile npz."""
import os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
OUT = os.path.join(os.path.dirname(HERE), "out")
import mhd_local as ml
from ballooning import unstable
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics
from run_main import a1_of_s, X, R0, A, B0, IP, KAPPA
tag = sys.argv[1]; H = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1
delta = 0.33 if tag == "pos" else -0.33
Pl = np.polynomial.Polynomial
FF = (Pl([-H, 0, 1]) * Pl(PolyProfiles.power(4, 1))).coef
PROF = PolyProfiles(PolyProfiles.power(1, 1), FF)
m = (X >= 0.05) & (X <= 0.95)
fn = os.path.join(OUT, f"q0_{tag}_H{H:.2f}.json")

JF = None   # flux-function part of R0*J_phi at the baseline, set after the baseline solve

def prof_for(bp):
    """Baseline: FF' ~ (psiN^2 - H)(1 - psiN^4). Scan: keep the baseline current-density shape
    J(x) ~ a_p R0^2 (1 - x) + c_F fF(x) fixed and move the share carried by p' with beta_p,
    so fF_new = JF - a_p (bp/0.65) R0^2 (1 - x). (Approximately fixed q profile.)"""
    if JF is None: return PROF
    return PolyProfiles(PolyProfiles.power(1, 1), (JF - AP * (bp / 0.65) * R0 ** 2 * Pl([1.0, -1.0])).coef)

def analyse(bp, shoot=False):
    PR = prof_for(bp)
    eq = solve_equilibrium(MillerBoundary(R0, A, KAPPA, delta), 257, IP, bp, B0, PR, R0=R0, a=A)
    globals()["_last_meta"] = eq.meta
    d, _, _ = diagnostics(eq)
    P = ml.profiles(ml.from_solver(eq, PR), X, ntheta=512, R0=R0, B0=B0)
    P["ratio"] = P["alpha"] / a1_of_s(P["s"]); P["ratio_eq"] = P["alpha_eq"] / a1_of_s(P["s_eq"])
    if shoot:
        for ks, ka, k in (("s", "alpha", "unst"), ("s_eq", "alpha_eq", "unst_eq")):
            P[k] = np.array([bool(unstable(s, a, thmax=(80 if s < 0.3 else 40) * np.pi)) if (s > 0 and mm) else False
                             for s, a, mm in zip(P[ks], P[ka], m)])
    g = dict(betap=d["betap"], betaN=d["betaN"], q0=d["q0"], q95=d["q95"], li3=d["li3"], converged=bool(eq.meta["final_change"] < 1e-8))
    return g, P

def summ(P):
    r = np.where(m & np.isfinite(P["ratio"]), P["ratio"], -np.inf); i = int(np.argmax(r))
    re = np.where(m & np.isfinite(P["ratio_eq"]), P["ratio_eq"], -np.inf); ie = int(np.argmax(re))
    dm = P["DM"][m]; neg = X[m][dm < 0]
    return dict(bal_ratio=float(r[i]), bal_psiN=float(X[i]), s=float(P["s"][i]), alpha=float(P["alpha"][i]),
                bal_ratio_eq=float(re[ie]), bal_psiN_eq=float(X[ie]), DM_min=float(dm.min()),
                DM_min_psiN=float(X[m][np.argmin(dm)]), mercier_unstable_psiN=[float(neg.min()), float(neg.max())] if neg.size else None,
                s_min=float(np.nanmin(P["s"][m])))

t0 = time.time(); res = dict(H=H, delta=delta, FF_coef=list(map(float, FF)))
g, P = analyse(0.65, shoot=True); g.update(summ(P))
AP, CF = _last_meta["a_p"], _last_meta["c_F"]
JF = AP * R0 ** 2 * Pl([1.0, -1.0]) + CF * Pl(FF)
res["scan_definition"] = "fixed current-density shape: fF = JF - a_p0 (beta_p/0.65) R0^2 (1 - psiN), JF from the baseline"
g["shoot_unstable_psiN"] = [float(z) for z in X[P["unst"]]]; g["shoot_unstable_psiN_req"] = [float(z) for z in X[P["unst_eq"]]]
res["baseline"] = g; np.savez(os.path.join(OUT, f"q0prof_{tag}_H{H:.2f}.npz"), **{k: np.asarray(v) for k, v in P.items()})
print("baseline", json.dumps(g), f"t={time.time()-t0:.0f}", flush=True); json.dump(res, open(fn, "w"), indent=1)
rows = []
for bp in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.65, 0.9, 1.2, 1.6):
    try:
        g, P = analyse(bp); g.update(summ(P)); rows.append(g)
    except ValueError as e:
        print("scan", bp, "no valid equilibrium in this family (F^2 < 0):", e, flush=True); continue
    print("scan", json.dumps(g), f"t={time.time()-t0:.0f}", flush=True); res["scan"] = rows; json.dump(res, open(fn, "w"), indent=1)
bps = np.array([r["betap"] for r in rows])
for key, f in (("ballooning_rmid", lambda s: s["bal_ratio"] - 1), ("ballooning_req", lambda s: s["bal_ratio_eq"] - 1),
               ("mercier", lambda s: -s["DM_min"])):
    v = np.array([f(r) for r in rows])
    if v[0] > 0: res[key] = dict(note="past threshold at lowest beta_p 0.05"); continue
    j = np.where(v > 0)[0]
    if j.size == 0: res[key] = dict(note="no crossing up to beta_p 1.6"); continue
    lo, hi = bps[j[0] - 1], bps[j[0]]
    for _ in range(12):
        if hi - lo < 2e-3: break
        mid = 0.5 * (lo + hi); g, P = analyse(mid)
        if f(summ(P)) > 0: hi = mid
        else: lo = mid
    g, P = analyse(hi, shoot=key.startswith("ball")); g.update(summ(P)); g["betap_crit"] = float(hi)
    if key.startswith("ball"):
        k = "unst" if key == "ballooning_rmid" else "unst_eq"
        g["shoot_unstable_psiN_at_crit"] = [float(z) for z in X[P[k]]]
        _, P2 = analyse(0.97 * hi, shoot=True); g["shoot_unstable_psiN_at_0p97crit"] = [float(z) for z in X[P2[k]]]
    res[key] = g; print(key, json.dumps(g), f"t={time.time()-t0:.0f}", flush=True); json.dump(res, open(fn, "w"), indent=1)
print("done", time.time() - t0, flush=True)
