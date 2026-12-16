"""Rerun Manav's SPARC-target design v32 with byot.py (same tuning) and export the
equilibrium to an npz in the Module 2/3 format used by field.ShapedField, plus the
vacuum-vessel inner wall, LCFS, q and F profiles, and TokaMaker's own B at check points.

Usage: python -u export_v32.py <config.json> <outdir>
"""
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import byot

cfg = json.load(open(sys.argv[1])); outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True)
tk, coil_dict, vv_boundary, vv_outer, coil_locs, info = byot.build_machine(cfg)
log = []
m, used = byot.tune(tk, cfg, coil_dict, log)
print('METRICS', json.dumps({k: v for k, v in m.items() if k != 'coil_currents_MA'}), flush=True)

psi_lcfs, psi_ax = [float(v) for v in tk.psi_bounds]   # (psi at LCFS, psi at axis)
print('psi_bounds', psi_lcfs, psi_ax, 'o_point', tk.o_point, flush=True)
ipsi = tk.get_field_eval('psi'); iB = tk.get_field_eval('B')

# regular grid covering the inside of the vacuum vessel with margin
Rg = np.linspace(vv_boundary[:, 0].min() - 0.06, vv_boundary[:, 0].max() + 0.06, 321)
Zg = np.linspace(vv_boundary[:, 1].min() - 0.06, vv_boundary[:, 1].max() + 0.06, 481)
RR, ZZ = np.meshgrid(Rg, Zg, indexing='ij')
pts = np.stack([RR.ravel(), ZZ.ravel()], -1)
psi_tm = ipsi.eval(pts)[:, 0].reshape(RR.shape)
B_tm = iB.eval(pts).reshape(RR.shape + (3,))

# profiles in normalized flux psiN = (psi - psi_ax)/(psi_lcfs - psi_ax) (0 axis, 1 LCFS)
xF = np.linspace(0.0, 1.0, 201)
prof = tk.get_profiles(psi=xF)
xpr, F, Fp, P, Pp = [np.asarray(v) for v in prof]
qpsi, qv = tk.get_q(psi=np.linspace(0.01, 0.99, 99))[:2]
lcfs = tk.trace_surf(1.0 - 1e-4)
if lcfs is None:
    lcfs = tk.trace_surf(0.999)
xpts, _ = tk.get_xpoints()
np.savez(os.path.join(outdir, 'sparc_v32_tokamaker.npz'),
         R=Rg, Z=Zg, psi_tokamaker=psi_tm, B_tokamaker=B_tm,
         psi_lcfs_tm=psi_lcfs, psi_axis_tm=psi_ax,
         R_axis=float(tk.o_point[0]), Z_axis=float(tk.o_point[1]),
         xF=xpr, F=F, Fprime=Fp, P=P, Pprime=Pp, qpsi=np.asarray(qpsi), q=np.asarray(qv),
         Rb=lcfs[:, 0], Zb=lcfs[:, 1], wall_R=vv_boundary[:, 0], wall_Z=vv_boundary[:, 1],
         vv_outer_R=vv_outer[:, 0], vv_outer_Z=vv_outer[:, 1], coils=coil_locs,
         xpoints=np.array(xpts if xpts is not None else np.zeros((0, 2))),
         q0=m['q0'], q95=m['q95'], B0=cfg['B0'], R0_cfg=cfg['R0'], Ip=m['Ip_MA'] * 1e6,
         R_geo=m['R_geo'], a_geo=m['a_geo'], kappa=m['kappa'], delta=m['delta'])
json.dump(dict(metrics=m, settings_used=used, mesh=info, tuning_log=log,
               psi_lcfs_tm=psi_lcfs, psi_axis_tm=psi_ax),
          open(os.path.join(outdir, 'sparc_v32_tokamaker_metrics.json'), 'w'), indent=1)
print('saved', flush=True)
