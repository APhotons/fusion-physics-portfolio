"""Validation of the Lorentz operator with no field motion (Module 11)."""
import json, os, sys
import numpy as np
import collide as c
import orbits as ob

OUT = sys.argv[1] if len(sys.argv) > 1 else "../out"
rng = np.random.default_rng(42)
N, lam0, nu, dt = 20000, 0.8, 1.0, 0.01        # time in units of 1/nu
nsteps = 500
lam = np.full(N, lam0)
t = [0.0]; m1 = [lam.mean()]; m2 = [(lam ** 2).mean()]; s1 = [0.0]; s2 = [0.0]
for n in range(nsteps):
    lam = c.lorentz_kick(lam, nu * dt, rng)
    t.append((n + 1) * dt); m1.append(lam.mean()); m2.append((lam ** 2).mean())
    s1.append(lam.std() / np.sqrt(N)); s2.append((lam ** 2).std() / np.sqrt(N))
t, m1, m2, s1, s2 = map(np.array, (t, m1, m2, s1, s2))
th1 = lam0 * np.exp(-nu * t)
th2 = 1 / 3 + (lam0 ** 2 - 1 / 3) * np.exp(-3 * nu * t)
z1 = np.abs(m1 - th1)[1:] / s1[1:]
z2 = np.abs(m2 - th2)[1:] / s2[1:]
late = t > 3.0

# energy: kicks applied in the real tokamak field at fixed GC positions
tok = c.TOK
v = ob.speed_from_energy(1.0 * ob.KEV, c.M)
N2 = 5000
th = rng.uniform(0, 2 * np.pi, N2); rr = rng.uniform(0.05, 0.45, N2)
R = tok.R0 + rr * np.cos(th); Z = rr * np.sin(th)
l = rng.uniform(-1, 1, N2)
B = tok.Bmag(R, Z)
vpar = l * v; mu = c.M * v * v * (1 - l * l) / (2 * B)
E0 = c.energy(tok, R, Z, vpar, mu)
worst = 0.0
for k in range(1000):
    vpar, mu = c.collide_gc(tok, R, Z, vpar, mu, v, 0.05, rng)
    worst = max(worst, float(np.abs(c.energy(tok, R, Z, vpar, mu) / E0 - 1).max()))

res = dict(N=N, lambda0=lam0, nu_dt=nu * dt, t_max_over_tau=float(t[-1]),
           mean_lambda_max_abs_dev_sigma=float(z1.max()),
           mean_lambda_frac_within_2sigma=float((z1 < 2).mean()),
           mean_lambda2_max_abs_dev_sigma=float(z2.max()),
           mean_lambda2_frac_within_2sigma=float((z2 < 2).mean()),
           mean_lambda2_late_avg=float(m2[late].mean()),
           mean_lambda2_late_stderr=float(s2[late].mean()),
           energy_kicks=1000, energy_particles=N2, energy_nu_dt=0.05,
           energy_max_rel_change=worst)
np.savez(os.path.join(OUT, "validation_lorentz.npz"), t=t, m1=m1, m2=m2, s1=s1, s2=s2, th1=th1, th2=th2)
json.dump(res, open(os.path.join(OUT, "validation.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
