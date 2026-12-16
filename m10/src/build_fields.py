"""Convert the TokaMaker export into the ShapedField npz format and compare the
spline field with TokaMaker's own B. Also copies the Module 2 ITER-like equilibrium."""
from pathlib import Path as _PortfolioPath
import sys, os, json, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from field import ShapedField
from matplotlib.path import Path

OUT = os.path.join(os.path.dirname(HERE), 'out')
d = np.load(os.path.join(os.path.dirname(HERE), 'tm_run', 'sparc_v32_tokamaker.npz'))
step = int(sys.argv[1]) if len(sys.argv) > 1 else 4          # 0.5 cm grid -> 2 cm knots
R, Z = d['R'][::step], d['Z'][::step]
psi = (d['psi_tokamaker'] - d['psi_lcfs_tm'])[::step, ::step]   # zero on LCFS, B_R = -psi_Z/R
psi_axis = float(d['psi_axis_tm'] - d['psi_lcfs_tm'])
np.savez(os.path.join(OUT, 'eq_sparc_v32.npz'), R=R, Z=Z, psi=psi, psi_axis=psi_axis,
         R_axis=d['R_axis'], Z_axis=d['Z_axis'], xF=d['xF'], F=d['F'], Rb=d['Rb'], Zb=d['Zb'],
         xq=d['qpsi'], q=d['q'], q0=d['q0'], q95=d['q95'], delta=d['delta'], kappa=d['kappa'],
         B0=d['B0'], R0=d['R_geo'], a=d['a_geo'], Ip=d['Ip'], wall_R=d['wall_R'], wall_Z=d['wall_Z'])
f = ShapedField(os.path.join(OUT, 'eq_sparc_v32.npz'))
RR, ZZ = np.meshgrid(d['R'], d['Z'], indexing='ij')
inside = Path(np.c_[d['Rb'], d['Zb']]).contains_points(np.c_[RR.ravel(), ZZ.ravel()]).reshape(RR.shape)
BR, BP, BZ = f.B_cyl(RR[inside], ZZ[inside])
Bt = d['B_tokamaker'][inside]
Bp_tm = np.hypot(Bt[:, 0], Bt[:, 2])
err_pol = np.hypot(BR - Bt[:, 0], BZ - Bt[:, 2])
res = dict(knot_spacing_m=float(R[1] - R[0]),
           Bpol_rel_rms=float(np.sqrt(np.mean(err_pol ** 2)) / np.sqrt(np.mean(Bp_tm ** 2))),
           Bpol_max_abs_T=float(err_pol.max()),
           Btor_rel_max=float(np.max(np.abs(BP - Bt[:, 1]) / Bt[:, 1])),
           psiN_axis_check=float(f.psiN(f.R_axis, f.Z_axis)))
print(json.dumps(res))
json.dump(res, open(os.path.join(OUT, 'sparc_field_check.json'), 'w'), indent=1)
shutil.copy(str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/out/eq_pos.npz'), os.path.join(OUT, 'eq_iterlike.npz'))
