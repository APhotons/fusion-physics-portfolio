"""One collisionality point with the full operator:
python scan_heat.py NUSTAR [N] [T_keV] [mode]   mode = full (default) or pitch
Writes ../runs_heat/heat_<nustar>_<T>keV_<mode>.json and a small .npz (moments only)."""
import json, os, sys, time
import numpy as np
import heat as h
import collide as c
import msd

nustar = float(sys.argv[1])
N = int(sys.argv[2]) if len(sys.argv) > 2 else 4000
T_keV = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
mode = sys.argv[4] if len(sys.argv) > 4 else "full"
os.makedirs("../runs_heat", exist_ok=True)
tag = f"heat_{nustar:g}_{T_keV:g}keV_{mode}"
t0 = time.time()
o = h.run_heat(nustar, T_keV=T_keV, N=N, seed=int(1000 * nustar + (7 if mode == "pitch" else 0)) % 2**31,
               energy=(mode == "full"))
el = time.time() - t0
t = o["t"]; Tr = o["T_run"]
np.savez(f"../runs_heat/{tag}_raw.npz", t=t, X1=o["X1"].astype(np.float32), Xh=o["Xh"].astype(np.float32), Xg=o["Xg"].astype(np.float32),
         r=o["r"].astype(np.float32), Eo=o["Eo"].astype(np.float32))
lo = Tr / 3
D, eD = h.fit_cov(t, o["X1"].T, o["X1"].T, lo, Tr)
chi, echi = h.fit_cov(t, o["Xh"].T, o["Xh"].T, lo, Tr)
L21, eL21 = h.fit_cov(t, o["Xh"].T, o["X1"].T, lo, Tr)
# geometric-radius D as cross-check
rr = o["r"].T - o["r"].T[:, :1]
Dr, eDr = h.fit_cov(t, rr, rr, lo, Tr)
# primary estimator: multiple-time-origin increments of geometric r and Xg, lags [0.3, 0.5] T_run
rg = o["r"]
D_m, eD_m = msd.fit(t, rg, rg, 0.0, 0.3 * Tr, 0.5 * Tr)
chi_m, echi_m = msd.fit(t, o["Xg"], o["Xg"], 0.0, 0.3 * Tr, 0.5 * Tr)
L_m, eL_m = msd.fit(t, o["Xg"], rg, 0.0, 0.3 * Tr, 0.5 * Tr)
D_ms, eD_ms = msd.fit(t, o["X1"], o["X1"], 0.0, 0.3 * Tr, 0.5 * Tr)
chi_ms, echi_ms = msd.fit(t, o["Xh"], o["Xh"], 0.0, 0.3 * Tr, 0.5 * Tr)
# lag-window sensitivity (no bootstrap)
sens = {f"{a:g}-{b:g}": dict(D=msd.fit(t, rg, rg, 0.0, a * Tr, b * Tr, nboot=1)[0],
                             chi=msd.fit(t, o["Xg"], o["Xg"], 0.0, a * Tr, b * Tr, nboot=1)[0])
        for a, b in ((0.1, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5), (0.5, 0.6))}
chi_ch, info = h.chang_hinton_chi(nustar, c.TOK, 0.25, o["vT"])
meta = dict(nustar=nustar, T_keV=T_keV, mode=mode, N=N, nuhat=o["nuhat"], vT=o["vT"], orbit_dt=o["dt"],
            n_c=o["n_c"], T_run=Tr, nsteps=o["nsteps"], fit_from=lo, wall_s=el,
            D=D_m, D_err=eD_m, chi=chi_m, chi_err=echi_m, L_h1=L_m, L_h1_err=eL_m,
            D_rstar_msd=D_ms, D_rstar_msd_err=eD_ms, chi_rstar_msd=chi_ms, chi_rstar_msd_err=echi_ms,
            lag_sensitivity=sens, D_origin=D, D_origin_err=eD, D_geom=Dr, D_geom_err=eDr, chi_rstar_origin=chi, chi_rstar_origin_err=echi, L_h1_rstar_origin=L21,
            chi_CH=float(chi_ch), chi_over_CH=chi_m / float(chi_ch), CH_info=info,
            rk4_dE_max=o["rk4_dE_max"], meanE_end_over_T=float(o["Eo"][-1].mean()),
            meanE_all_over_T=float(o["Eo"].mean()), rms_X1_end=float(o["X1"][-1].std()),
            r_max=float(o["r"].max()))
X1 = o["X1"]; Xh = o["Xh"]
np.savez(f"../runs_heat/{tag}.npz", t=t, var1=X1.var(1), varh=Xh.var(1),
         cov=(X1 * Xh).mean(1) - X1.mean(1) * Xh.mean(1), meanE=o["Eo"].mean(1))
json.dump(meta, open(f"../runs_heat/{tag}.json", "w"), indent=1)
print(json.dumps({k: v for k, v in meta.items() if k not in ("CH_info", "lag_sensitivity")}))
