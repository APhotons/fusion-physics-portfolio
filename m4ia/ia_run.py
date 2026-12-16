"""ia_run.py: run ion-acoustic PIC cases and save raw time series.

Usage: python ia_run.py CASE [CASE ...]
Each CASE is name:tau:M:alpha:log2N:T[:loader], e.g. tau20:20:100:0.02:20:1600
loader = lattice (default, ordered positions + base-2 velocities) or halton.
Output: data/<name>.npz (t, ion/electron density mode, E mode, energies).
"""
import json
import os
import sys
import time

import numpy as np
from ia_pic2species import PIC2S, Species, load_species, load_halton

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)

K = 0.3          # k lambda_De
NX = 128         # cells (dx = 0.164 lambda_De)
DT = 0.25        # in 1/omega_pe
EVERY = 4        # record every 4 steps (every 1/omega_pe)


def run_case(spec):
    parts = spec.split(":")
    name, tau, M, alpha, lgN, T = parts[:6]
    loader = parts[6] if len(parts) > 6 else "lattice"
    tau, M, alpha, N, T = float(tau), float(M), float(alpha), 2 ** int(lgN), float(T)
    L = 2 * np.pi / K
    vti = np.sqrt(1.0 / tau / M)
    if loader == "halton":
        xe, ve = load_halton(N, L, 1.0, 3, alpha)
        xi, vi = load_halton(N, L, vti, 5, alpha)
    else:
        xe, ve = load_species(N, L, 1.0, alpha)
        xi, vi = load_species(N, L, vti, alpha)
    sim = PIC2S(L, NX, [Species("e", xe, ve, -1.0, -1.0, L),
                        Species("i", xi, vi, +1.0, 1.0 / M, L)], DT)
    tic = time.time()
    d = sim.run(T, mode=1, every=EVERY, progress=2000)
    el = time.time() - tic
    Etot = d["WE"] + d["KE"].sum(axis=1)
    meta = dict(name=name, tau=tau, M=M, alpha=alpha, N_per_species=N,
                T=T, loader=loader, k=K, L=L, Nx=NX, dt=DT, record_every=EVERY,
                vti=vti, runtime_s=el,
                energy_rel_drift=float((Etot[-1] - Etot[0]) / Etot[0]),
                energy_rel_maxdev=float(np.max(np.abs(Etot - Etot[0])) / Etot[0]),
                momentum_max_abs=float(np.max(np.abs(d["P"]))))
    np.savez_compressed(os.path.join(DATA, name + ".npz"), t=d["t"],
                        n_e=d["nmode"][:, 0], n_i=d["nmode"][:, 1],
                        E1=d["Emode"], WE=d["WE"], KE=d["KE"],
                        P=d["P"], meta=json.dumps(meta))
    print(f"[{name}] done in {el:.0f} s, energy drift "
          f"{meta['energy_rel_drift']:.2e}", flush=True)


if __name__ == "__main__":
    for spec in sys.argv[1:]:
        print(f"[start] {spec}", flush=True)
        run_case(spec)
