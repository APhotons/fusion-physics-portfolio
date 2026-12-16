"""Validate the full test-particle operator (Module 11b).
python3 validate_full.py ../out  -> out/validation_full.json, out/validation_full.npz"""
import json, sys, time
import numpy as np
from scipy import stats
import fullop as fo
import orbits as ob

OUT = sys.argv[1] if len(sys.argv) > 1 else "../out"
res = {}

# 1. stationarity identity A = dD/dE + D (1/(2E) - 1/T) on a grid (T = 1)
E = np.linspace(0.01, 12, 2000)
A = np.array([fo.energy_moments(e, 1.0)[0] for e in E])
D = np.array([fo.energy_moments(e, 1.0)[1] for e in E])
rhs = np.gradient(D, E) + D * (1 / (2 * E) - 1.0)
res["identity_max_abs_diff_over_max_abs_A"] = float(np.abs(A - rhs)[2:-2].max() / np.abs(A).max())

# 2. relaxation from two monoenergetic starts, operator only (time in 1/nu_hat)
N, dtn, nsteps, every = 100000, 0.002, 15000, 100
t = np.arange(0, nsteps + 1, every) * dtn
runs = {}
for tag, E0 in (("hot", 4.0), ("cold", 0.2)):
    rng = np.random.default_rng(7)
    lam = np.full(N, 0.8) if E0 is not None else rng.uniform(-1, 1, N)
    Ei = np.full(N, E0) if E0 is not None else rng.gamma(1.5, 1.0, N)
    t0 = time.time()
    L, Es = fo.relax_only(lam, Ei, 1.0, dtn, nsteps, every, 1000 if tag == "hot" else 5000000)
    mE = Es.mean(1); sE = Es.std(1) / np.sqrt(N)
    late = t >= 20.0
    fin = Es[-1]
    ks = stats.kstest(fin, stats.gamma(1.5).cdf)
    # histogram chi-square against Maxwellian on 30 equal-probability bins
    edges = stats.gamma(1.5).ppf(np.linspace(0, 1, 31)); edges[-1] = np.inf
    cnt = np.histogram(fin, edges)[0]
    chi2 = float(((cnt - N / 30) ** 2 / (N / 30)).sum())
    runs[tag] = dict(meanE=mE, seE=sE, lam2=(L ** 2).mean(1), final=fin)
    res[f"relax_{tag}"] = dict(
        E0_over_T=E0, N=N, nuhat_dt=dtn, t_end_nuhat=float(t[-1]),
        mean_E_over_T_late=float(mE[late].mean()),
        mean_E_late_stderr_one_sample=float(sE[late].mean()),
        mean_E_final=float(mE[-1]), var_E_final=float(fin.var()),
        var_E_maxwell=1.5,
        mean_lam2_final=float((L[-1] ** 2).mean()),
        ks_stat=float(ks.statistic), ks_p=float(ks.pvalue),
        chi2_30bins=chi2, chi2_dof=29,
        chi2_p=float(stats.chi2.sf(chi2, 29)),
        time_mean_E_stays_within_1pct_of_1p5=float(t[np.where(np.abs(mE / 1.5 - 1) >= 0.01)[0].max() + 1]) if (np.abs(mE / 1.5 - 1) >= 0.01).any() else 0.0,
        wall_s=time.time() - t0)
    print(tag, json.dumps(res[f"relax_{tag}"]))

# 2b. pitch-angle step-size check: Maxwellian start, 10x smaller step
rng = np.random.default_rng(8)
L, Es = fo.relax_only(rng.uniform(-1, 1, N), rng.gamma(1.5, 1.0, N), 1.0, 0.001, 5000, 500, 20000000)
res["small_step_check"] = dict(nuhat_dt=0.001, t_end=5.0, mean_lam2_final=float((L[-1] ** 2).mean()),
                               mean_lam2_stderr=float((L[-1] ** 2).std() / np.sqrt(N)),
                               mean_E_final=float(Es[-1].mean()), mean_E_stderr=float(Es[-1].std() / np.sqrt(N)))
print(res["small_step_check"])

# 3. numba pusher equals Module 3 gc_rhs
tok = fo.TOK
rng = np.random.default_rng(3)
R = tok.R0 + 0.3 * rng.uniform(-1, 1, 50); Z = 0.3 * rng.uniform(-1, 1, 50)
vp = 3e5 * rng.uniform(-1, 1, 50); mu = 1e-16 * rng.uniform(0, 1, 50)
ref = ob.gc_rhs(tok, R, Z, vp, mu, fo.M, fo.QC)
new = np.array([fo.gc_rhs(R[i], Z[i], vp[i], mu[i], fo.M, fo.QC, tok.R0, tok.a, tok.B0, tok.q0, tok.dq)
                for i in range(50)]).T
rel = max(np.abs(new[0] - ref[0]).max() / np.abs(ref[0]).max(),
          np.abs(new[1] - ref[2]).max() / np.abs(ref[2]).max(),
          np.abs(new[2] - ref[3]).max() / np.abs(ref[3]).max())
res["numba_rhs_max_rel_diff_vs_module3"] = float(rel)
res["brag_over_nuhat"] = fo.BRAG_OVER_NUHAT
res["brag_over_nuhat_analytic"] = 4 / (3 * np.sqrt(2 * np.pi))
json.dump(res, open(f"{OUT}/validation_full.json", "w"), indent=1)
np.savez_compressed(f"{OUT}/validation_full.npz", t=t,
                    **{f"{k}_meanE": v["meanE"] for k, v in runs.items()},
                    **{f"{k}_seE": v["seE"] for k, v in runs.items()},
                    **{f"{k}_lam2": v["lam2"] for k, v in runs.items()},
                    **{f"{k}_final": v["final"].astype(np.float32) for k, v in runs.items()})
print(json.dumps({k: v for k, v in res.items() if not k.startswith("relax")}))
