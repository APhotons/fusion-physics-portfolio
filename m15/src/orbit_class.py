"""orbit_class.py : (1) classify beam-ion birth orbits (trapped if v_par changes sign within 3000
collisionless GC steps of 0.3 m) and record the largest psiN reached; (2) follow four 1 MeV ions
with drag for the orbit figure (trajectory saved every 10 steps)."""
from pathlib import Path as _PortfolioPath
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/src'))
from field import ShapedField
from orbits import gc_push
from nbi import M_D, E_CH, KEV
import slow

OUT = os.path.join(os.path.dirname(HERE), "out")
f = ShapedField(os.path.join(OUT, "eq_pos.npz"))
res = {}
for suf in ("", "_ctr"):
    for E in (100, 500, 1000):
        p = os.path.join(OUT, f"birth_{E}keV{suf}.npz")
        if not os.path.exists(p):
            continue
        d = np.load(p)
        sel = np.arange(0, d["R"].size, 4)
        v = np.sqrt(2 * E * KEV / M_D)
        r = gc_push(f, d["R"][sel], d["phi"][sel], d["Z"][sel], d["vpar"][sel], d["mu"][sel], M_D, E_CH,
                    0.3 / v, 3000, save_every=1)
        tr = r["vpar"].min(0) * np.sign(d["vpar"][sel]) < 0
        ps = f.psiN(r["R"], r["Z"])
        pb = d["psiN_birth"][sel]
        res[f"{E}keV{suf}"] = dict(n=int(sel.size), trapped_frac=float(tr.mean()),
                                  min_birth_psiN_trapped=float(pb[tr].min()) if tr.any() else None,
                                  max_psiN_reached=float(np.nanmax(ps)),
                                  frac_reaching_psiN_1_collisionless=float(np.mean(np.nanmax(ps, 0) >= 1.0)),
                                  t_window_s=float(3000 * 0.3 / v))
        print(E, suf, res[f"{E}keV{suf}"], flush=True)
json.dump(res, open(os.path.join(OUT, "orbit_class.json"), "w"), indent=1)

d = np.load(os.path.join(OUT, "birth_1000keV.npz"))
pick = [int(np.argmin(np.abs(d["psiN_birth"] - t) + 10 * (d["R"] < f.R_axis) * (t > 0.4))) for t in (0.05, 0.34, 0.6, 0.86)]
r = slow.follow(f, d["R"][pick], d["phi"][pick], d["Z"][pick], d["vpar"][pick], d["mu"][pick], 1000.0,
                n_tr=60, traj_idx=range(4), traj_every=10)
np.savez(os.path.join(OUT, "traj_1000keV.npz"), psiN_birth=d["psiN_birth"][pick], status=r["status"],
         **{f"traj_{j}": v for j, v in r["traj"].items()})
print("traj done", d["psiN_birth"][pick], r["status"])
