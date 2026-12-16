"""Validation of the pitch + energy operator with no field motion (Module 11 heat extension).
Time unit 1/nuhat, energy unit T.
 A. Monoenergetic beam E0 = 4 T, lam0 = 0.8 relaxes: <E> -> 1.5 T, shape -> Maxwellian, <lam^2> -> 1/3.
 B. Cold beam E0 = 0.2 T, same checks.
 C. Stationarity: a Maxwellian start stays Maxwellian (discretisation bias of <E>).
 D. Pitch-only limit (energy off, fixed x = 1) reproduces the earlier Lorentz moment check.
 E. Small-dt rate check: d<E>/dt and d Var(E)/dt over one short step vs the operator's
    analytic drift and diffusion averaged over the same markers.
"""
import json, os, sys
import numpy as np
from scipy import stats
import heat as h

OUT = sys.argv[1] if len(sys.argv) > 1 else "../out_heat"
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(7)
dt = 0.02
res = {}
store = {}


def relax(E0, lam0, N=100000, tmax=40.0, tag="A"):
    E = np.full(N, E0); lam = np.full(N, lam0)
    nst = int(round(tmax / dt))
    t, mE, sE, m2 = [0.0], [E.mean()], [0.0], [(lam ** 2).mean()]
    for n in range(nst):
        lam, E = h.kick(lam, E, 1.0, 1.0, dt, rng)
        if (n + 1) % 10 == 0:
            t.append((n + 1) * dt); mE.append(E.mean()); sE.append(E.std() / np.sqrt(N)); m2.append((lam ** 2).mean())
    t, mE, sE, m2 = map(np.array, (t, mE, sE, m2))
    late = t >= 0.75 * tmax
    ks = stats.kstest(E, stats.gamma(1.5).cdf)
    # second moment: Maxwellian <E^2> = 15/4
    r = dict(E0=E0, lam0=lam0, N=N, nu_dt=dt, tmax_nuhat=tmax,
             meanE_final=float(E.mean()), meanE_final_stderr=float(E.std() / np.sqrt(N)),
             meanE_late_avg=float(mE[late].mean()), meanE_rel_err=float(mE[late].mean() / 1.5 - 1),
             meanE2_final=float((E ** 2).mean()), meanE2_theory=3.75,
             KS_D=float(ks.statistic), KS_p=float(ks.pvalue),
             lam2_final=float((lam ** 2).mean()), lam_final=float(lam.mean()),
             t_meanE_within_2pct=float(t[np.argmax(np.abs(mE / 1.5 - 1) < 0.02)]))
    store[tag] = dict(t=t, mE=mE, m2=m2, Efinal=E.copy())
    return r


res["A_hot_beam"] = relax(4.0, 0.8, tag="A")
res["B_cold_beam"] = relax(0.2, 0.8, tag="B")

# C: stationarity
N = 200000
E = rng.gamma(1.5, 1.0, N); lam = rng.uniform(-1, 1, N)
E_in = E.mean()
for n in range(1000):
    lam, E = h.kick(lam, E, 1.0, 1.0, dt, rng)
ks = stats.kstest(E, stats.gamma(1.5).cdf)
res["C_stationary"] = dict(N=N, steps=1000, nu_dt=dt, meanE_start=float(E_in), meanE_end=float(E.mean()),
                           meanE_end_stderr=float(E.std() / np.sqrt(N)), KS_D=float(ks.statistic),
                           KS_p=float(ks.pvalue), lam2_end=float((lam ** 2).mean()))
# dt sensitivity of the stationary mean energy
for dtt in (0.05, 0.1):
    E = rng.gamma(1.5, 1.0, N); lam = rng.uniform(-1, 1, N)
    for n in range(int(20 / dtt)):
        lam, E = h.kick(lam, E, 1.0, 1.0, dtt, rng)
    res["C_stationary"][f"meanE_end_nu_dt_{dtt}"] = float(E.mean())
E = rng.gamma(1.5, 1.0, N); lam = rng.uniform(-1, 1, N)
for n in range(2000):
    lam, E = h.kick(lam, E, 1.0, 1.0, 0.005, rng)
ks = stats.kstest(E, stats.gamma(1.5).cdf)
res["C_stationary"].update(meanE_end_nu_dt_0p005=float(E.mean()), KS_D_nu_dt_0p005=float(ks.statistic),
                           KS_p_nu_dt_0p005=float(ks.pvalue))

# D: pitch-only limit at x = 1, same test as the original validate.py (nu = nu_D(1)),
# repeated over 12 seeds, and compared with the original collide.lorentz_kick on the same seeds.
import collide as c
N = 20000; lam0 = 0.8
nuD1 = float(h.rates(1.0, 1.0)[0])
dtD = 0.01 / nuD1


def zrun(seed, new=True):
    r = np.random.default_rng(seed); lam = np.full(N, lam0); E = np.ones(N); z1 = []; z2 = []; m1 = []; m2 = []
    for n in range(500):
        if new:
            lam, E = h.kick(lam, E, 1.0, 1.0, dtD, r, energy=False)
        else:
            lam = c.lorentz_kick(lam, 0.01, r)
        tt = (n + 1) * 0.01
        z1.append((lam.mean() - lam0 * np.exp(-tt)) / (lam.std() / np.sqrt(N)))
        z2.append(((lam ** 2).mean() - (1 / 3 + (lam0 ** 2 - 1 / 3) * np.exp(-3 * tt))) / ((lam ** 2).std() / np.sqrt(N)))
        m1.append(lam.mean()); m2.append((lam ** 2).mean())
    return np.array(z1), np.array(z2), np.array(m1), np.array(m2), bool(np.all(E == 1.0))


Zn = [zrun(s, True) for s in range(12)]
Zo = [zrun(s, False) for s in range(12)]
z1n = np.array([z[0] for z in Zn]); z2n = np.array([z[1] for z in Zn])
z1o = np.array([z[0] for z in Zo])
res["D_pitch_only"] = dict(N=N, seeds=12, nuD_at_x1_over_nuhat=nuD1, nuD_dt=0.01, t_max_nuD=5.0,
                           mean_lambda_frac_within_2sigma=float((np.abs(z1n) < 2).mean()),
                           mean_lambda_rms_z=float(np.sqrt((z1n ** 2).mean())),
                           mean_lambda2_frac_within_2sigma=float((np.abs(z2n) < 2).mean()),
                           mean_lambda2_rms_z=float(np.sqrt((z2n ** 2).mean())),
                           identical_to_original_lorentz_kick=bool(np.allclose(z1n, z1o)),
                           energy_unchanged=all(z[4] for z in Zn))
t = np.arange(1, 501) * 0.01
store["D"] = dict(t=t, m1=Zn[0][2], m2=Zn[0][3])

# E: one-step drift and diffusion of energy vs analytic coefficients
N = 4000000; dts = 1e-3
for x0 in (0.5, 1.0, 2.0):
    E0 = x0 ** 2
    E = np.full(N, E0); lam = np.zeros(N)
    _, E1 = h.kick(lam, E, 1.0, 1.0, dts, rng, pitch=False)
    nuD, nuE, G = h.rates(x0, 1.0)
    drift_th = -2 * nuE * (x0 ** 2 - x0 * (2 / np.sqrt(np.pi)) * np.exp(-x0 ** 2) / (2 * G))
    diff_th = 4 * E0 * nuE
    res[f"E_rates_x{x0:g}"] = dict(drift_meas=float((E1 - E0).mean() / dts), drift_theory=float(drift_th),
                                   drift_stderr=float((E1 - E0).std() / np.sqrt(N) / dts),
                                   diffusion_meas=float(((E1 - E0) ** 2).mean() / dts), diffusion_theory=float(diff_th),
                                   nuE_over_nuhat=float(nuE), nuD_over_nuhat=float(nuD))

np.savez(os.path.join(OUT, "validation_heat.npz"),
         **{f"{k}_{kk}": v for k, d in store.items() for kk, v in d.items()})
json.dump(res, open(os.path.join(OUT, "validation_heat.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
