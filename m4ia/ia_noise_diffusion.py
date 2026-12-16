"""Measure PIC velocity diffusion of electrons in a thermal plasma (no wave), same setup as the
ion-acoustic runs (lattice quiet start, 2^20 per species, Te/Ti = 20, mi/me = 100). The diffusion
coefficient D gives an effective collision rate for trapped electrons, nu ~ D / dv_trap^2."""
import json, time
import numpy as np
from ia_pic2species import PIC2S, Species, load_species
K, NX, DT, tau, M = 0.3, 128, 0.25, 20.0, 100.0
L = 2 * np.pi / K; N = 2 ** 20
xe, ve = load_species(N, L, 1.0, 0.0); xi, vi = load_species(N, L, np.sqrt(1 / tau / M), 0.0)
sim = PIC2S(L, NX, [Species("e", xe, ve, -1.0, -1.0, L), Species("i", xi, vi, 1.0, 1.0 / M, L)], DT)
v0 = sim.sp[0].v.copy(); slow = np.abs(v0) < 0.3
ts, msd_all, msd_slow = [], [], []
tic = time.time(); t = 0.0
for chunk in range(16):
    sim.run(100.0, every=1000)
    t += 100.0
    dv = sim.sp[0].v - v0
    ts.append(t); msd_all.append(float(np.mean(dv ** 2))); msd_slow.append(float(np.mean(dv[slow] ** 2)))
    print(f"t={t:.0f} msd_all={msd_all[-1]:.3e} msd_slow={msd_slow[-1]:.3e}", flush=True)
ts = np.array(ts)
D_all = float(np.polyfit(ts[2:], msd_all[2:], 1)[0] / 2); D_slow = float(np.polyfit(ts[2:], msd_slow[2:], 1)[0] / 2)
phi = 0.0145  # e phi / Te at the fit-window start of the tau20 alpha 0.02 run (ion density amplitude, Boltzmann electrons)
dv_trap = 2 * np.sqrt(phi)
out = dict(D_all=D_all, D_slow=D_slow, dv_trap=dv_trap, nu_est_slow=D_slow / dv_trap ** 2, nu_est_all=D_all / dv_trap ** 2,
           t=ts.tolist(), msd_all=msd_all, msd_slow=msd_slow, runtime_s=time.time() - tic)
json.dump(out, open("results_noise_diffusion.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if not isinstance(v, list)}, indent=1))
