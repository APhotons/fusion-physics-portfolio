"""One collisionality point: python scan.py NUSTAR [N] -> ../runs/nustar_<x>.npz"""
import json, sys, time
import numpy as np
import collide as c
import orbits as ob

nustar = float(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
E = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
tok = c.TOK; r0 = 0.25
tag = "" if E == 1.0 else f"_E{E:g}keV"
v = ob.speed_from_energy(E * ob.KEV, c.M)
eps = r0 / tok.R0; q = float(tok.q_of_r(r0))
nu = nustar * eps ** 1.5 * v / (q * tok.R0)
tau_ps = 3 * nu * (q * tok.R0 / v) ** 2          # parallel diffusion time over qR
sc = ob.speed_from_energy(ob.KEV, c.M) / v       # time scaling vs 1 keV
dt = min(5e-7 * sc, 0.05 / nu)
T = max(5 / nu, 12 * tau_ps, 1.5e-3 * sc)
t0 = time.time()
o = c.run(nu, E_keV=E, r0=r0, N=N, dt=dt, T=T, nsave=200, seed=int(1000 * nustar) % 2**31)
el = time.time() - t0
lo = T / 3
Ds, eDs = c.fit_D(o["t"], o["rstar"], lo, T)
Dr, eDr = c.fit_D(o["t"], o["r"], lo, T)
meta = dict(nustar=nustar, nu=nu, N=N, dt=dt, T=T, nsteps=int(np.ceil(T / dt)), fit_from=lo,
            D_rstar=Ds, D_rstar_err=eDs, D_r=Dr, D_r_err=eDr, wall_s=el,
            max_abs_dE=float(np.abs(o["dE"]).max()), eps=eps, q=q, v=v,
            r_max=float(o["r"].max()), E_keV=E,
            rms_spread_end=float((o["rstar"][-1] - o["rstar"][0]).std()))
np.savez(f"../runs/nustar_{nustar:g}{tag}.npz", t=o["t"], r=o["r"].astype(np.float32),
         rstar=o["rstar"].astype(np.float32), lam=o["lam"].astype(np.float32))
json.dump(meta, open(f"../runs/nustar_{nustar:g}{tag}.json", "w"), indent=1)
print(json.dumps(meta))
