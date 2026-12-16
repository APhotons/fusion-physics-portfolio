"""run_crit.py : critical beta_p (and beta_N) where the first surface (0.05 <= psiN <= 0.95)
reaches the s-alpha first-stability boundary, and where Mercier D_M first goes negative,
for delta = +0.33 and -0.33 at Ip = 15 MA. Bisection on beta_p; final point confirmed by
direct shooting of the s-alpha equation on every surface. Also: Mercier convergence check.
Writes out/crit.json."""
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(os.path.dirname(HERE), "out")
from run_main import analyse, a1_of_s, X
from ballooning import unstable
import mhd_local as ml
from gs_solver import MillerBoundary, solve_equilibrium
from run_main import PROF, R0, A, B0, IP, KAPPA

LO, HI = 0.05, 0.95
m = (X >= LO) & (X <= HI)


def bal_margin(P, key_s="s", key_a="alpha"):
    r = P[key_a] / a1_of_s(P[key_s])
    r = np.where(m & np.isfinite(r), r, -np.inf)
    i = int(np.argmax(r))
    return float(r[i]), i


def mer_margin(P):
    return float(P["DM"][m].min())


def bisect(delta, f, lo, hi, n=12):
    """f(P) crosses 0 between beta_p = lo (f<0, stable) and hi (f>0)."""
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        g, P = analyse(delta, mid)
        if f(P) > 0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 2e-3:
            break
    g, P = analyse(delta, hi)
    return hi, g, P


res = {}
t0 = time.time()
for tag, delta in (("pos", 0.33), ("neg", -0.33)):
    out = {}
    # coarse low-beta scan
    rows = []
    for bp in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5):
        g, P = analyse(delta, bp)
        bm, i = bal_margin(P)
        bme, ie = bal_margin(P, "s_eq", "alpha_eq")
        rows.append(dict(betap=bp, betaN=g["betaN"], q0=g["q0"], q95=g["q95"], bal_ratio=bm, at_psiN=float(X[i]),
                         bal_ratio_req=bme, at_psiN_req=float(X[ie]), DM_min=mer_margin(P),
                         DM_min_psiN=float(X[m][np.argmin(P["DM"][m])])))
        print(tag, rows[-1], flush=True)
    out["low_beta_scan"] = rows
    # ballooning critical (midplane half-width r)
    for key, fs in (("ballooning_rmid", lambda P: bal_margin(P)[0] - 1),
                    ("ballooning_req", lambda P: bal_margin(P, "s_eq", "alpha_eq")[0] - 1),
                    ("mercier", lambda P: -mer_margin(P))):
        bps = np.array([r["betap"] for r in rows])
        vals = np.array([(r["bal_ratio"] - 1) if key == "ballooning_rmid" else
                         (r["bal_ratio_req"] - 1) if key == "ballooning_req" else -r["DM_min"] for r in rows])
        if vals[0] > 0:
            out[key] = dict(note="already past the boundary at the lowest beta_p scanned", betap_lowest=float(bps[0]),
                            value_at_lowest=float(vals[0]))
            print(tag, key, out[key], flush=True)
            continue
        j = np.where(vals > 0)[0]
        if j.size == 0:
            out[key] = dict(note="no crossing up to beta_p 0.5")
            continue
        j = j[0]
        bpc, g, P = bisect(delta, fs, bps[j - 1], bps[j])
        d = dict(betap_crit=bpc, betaN_crit=g["betaN"], betat_crit=g["betat"], q0=g["q0"], q95=g["q95"])
        if key.startswith("ballooning"):
            ks, ka = ("s", "alpha") if key == "ballooning_rmid" else ("s_eq", "alpha_eq")
            bm, i = bal_margin(P, ks, ka)
            d.update(first_psiN=float(X[i]), s=float(P[ks][i]), alpha=float(P[ka][i]), ratio=bm)
            # direct shooting confirmation on all surfaces at beta_p crit and at 0.97 beta_p crit
            sh = [bool(unstable(s, a, thmax=(80 if s < 0.3 else 40) * np.pi)) if s > 0 else False
                  for s, a in zip(P[ks][m], P[ka][m])]
            d["shoot_unstable_surfaces_at_crit"] = [float(z) for z in X[m][np.array(sh)]]
            g2, P2 = analyse(delta, 0.97 * bpc)
            sh2 = [bool(unstable(s, a, thmax=(80 if s < 0.3 else 40) * np.pi)) if s > 0 else False
                   for s, a in zip(P2[ks][m], P2[ka][m])]
            d["shoot_unstable_surfaces_at_0p97crit"] = [float(z) for z in X[m][np.array(sh2)]]
        else:
            d.update(first_psiN=float(X[m][np.argmin(P["DM"][m])]), DM_min=mer_margin(P))
        out[key] = d
        print(tag, key, d, f"t={time.time()-t0:.0f}", flush=True)
        res[tag] = out
        json.dump(res, open(os.path.join(OUT, "crit.json"), "w"), indent=1)
    res[tag] = out
    json.dump(res, open(os.path.join(OUT, "crit.json"), "w"), indent=1)

# Mercier convergence (baseline, delta = +0.33 and -0.33): grid and poloidal resolution
conv = {}
for tag, delta in (("pos", 0.33), ("neg", -0.33)):
    b = MillerBoundary(R0, A, KAPPA, delta)
    rows = {}
    for nR in (193, 257, 385):
        eq = solve_equilibrium(b, nR, IP, 0.65, B0, PROF, R0=R0, a=A)
        v = ml.from_solver(eq, PROF)
        for nth in ((256, 512, 1024) if nR == 257 else (512,)):
            P = ml.profiles(v, X, ntheta=nth, R0=R0, B0=B0)
            rows[f"nR{nR}_nth{nth}"] = {f"DM_psiN{z}": float(np.interp(z, X, P["DM"])) for z in (0.1, 0.3, 0.5, 0.8)}
    conv[tag] = rows
    print(tag, json.dumps(rows), flush=True)
res["mercier_convergence"] = conv
json.dump(res, open(os.path.join(OUT, "crit.json"), "w"), indent=1)
print("done", time.time() - t0)
