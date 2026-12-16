"""run_main.py : baseline Mercier + s-alpha analysis of the Module 2 equilibria (delta = +/-0.33)
and a beta_p scan at fixed Ip = 15 MA. Writes out/main.json and out/profiles_*.npz."""
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(os.path.dirname(HERE), "out")
import mhd_local as ml
from ballooning import unstable
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics

R0, A, B0, IP, KAPPA = 6.2, 2.0, 5.3, 15.0e6, 1.7
PROF = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
X = np.linspace(0.02, 0.98, 97)
bnd = json.load(open(os.path.join(OUT, "salpha_boundary.json")))
Sb, A1b = np.array(bnd["s"]), np.array(bnd["alpha1"])


def a1_of_s(s):
    """first-stability alpha from the shooting table (linear interpolation; s below the table
    uses the table's first point scaled to 0 at s = 0 is NOT assumed: returns nan for s < 0.02)."""
    s = np.asarray(s, float)
    out = np.interp(np.log(np.maximum(s, 1e-9)), np.log(Sb), A1b)   # interpolate in log s
    return np.where((s >= Sb[0]) & (s <= Sb[-1]), out, np.nan)


def analyse(delta, betap, nR=257, shoot=False):
    t0 = time.time()
    b = MillerBoundary(R0, A, KAPPA, delta)
    eq = solve_equilibrium(b, nR, IP, betap, B0, PROF, R0=R0, a=A)
    d, _, _ = diagnostics(eq)
    v = ml.from_solver(eq, PROF)
    P = ml.profiles(v, X, ntheta=512, R0=R0, B0=B0)
    a1 = a1_of_s(P["s"])
    P["alpha1"] = a1
    P["ratio"] = P["alpha"] / a1
    if shoot:
        P["unstable_shoot"] = np.array([unstable(s, a, thmax=(80 if s < 0.3 else 40) * np.pi)
                                        if s > 0 else False for s, a in zip(P["s"], P["alpha"])])
    g = dict(delta=delta, betap_target=betap, betap=d["betap"], betaN=d["betaN"], betat=d["betat"],
             q0=d["q0"], q95=d["q95"], li3=d["li3"], p0_Pa=d["p0_Pa"], seconds=time.time() - t0)
    return g, P


def summarize(P, lo=0.05, hi=0.95):
    m = (P["x"] >= lo) & (P["x"] <= hi) & np.isfinite(P["ratio"])
    i = np.argmax(np.where(m, P["ratio"], -np.inf))
    mer = (P["x"] >= lo) & (P["x"] <= hi)
    neg = P["x"][mer][P["DM"][mer] < 0]
    q1 = P["x"][np.argmin(np.abs(P["q"] - 1))] if P["q"].min() < 1 else None
    return dict(max_alpha_over_alpha1=float(P["ratio"][i]), at_psiN=float(P["x"][i]),
                s_there=float(P["s"][i]), alpha_there=float(P["alpha"][i]),
                mercier_unstable_psiN=[float(neg.min()), float(neg.max())] if neg.size else None,
                n_mercier_unstable_surfaces=int(neg.size), psiN_q_eq_1=None if q1 is None else float(q1),
                n_ballooning_unstable_shoot=int(P["unstable_shoot"][m].sum()) if "unstable_shoot" in P else None)


if __name__ == "__main__":
    res = dict(baseline={}, scan={})
    for tag, delta in (("pos", 0.33), ("neg", -0.33)):
        g, P = analyse(delta, 0.65, shoot=True)
        g.update(summarize(P))
        res["baseline"][tag] = g
        np.savez(os.path.join(OUT, f"profiles_{tag}.npz"), **{k: np.asarray(v) for k, v in P.items()})
        print(tag, json.dumps(g), flush=True)
        json.dump(res, open(os.path.join(OUT, "main.json"), "w"), indent=1)
    for tag, delta in (("pos", 0.33), ("neg", -0.33)):
        rows = []
        for bp in (0.3, 0.65, 1.0, 1.4, 1.8, 2.2, 2.7, 3.2):
            g, P = analyse(delta, bp)
            g.update(summarize(P))
            rows.append(g)
            np.savez(os.path.join(OUT, f"scan_{tag}_bp{bp:.2f}.npz"), **{k: np.asarray(v) for k, v in P.items()})
            print(tag, bp, json.dumps(g), flush=True)
            res["scan"][tag] = rows
            json.dump(res, open(os.path.join(OUT, "main.json"), "w"), indent=1)
