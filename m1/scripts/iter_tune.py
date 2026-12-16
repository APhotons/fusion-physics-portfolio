"""ITER tuning scan: same machine and shape targets as iter_baseline.py, but Ip = 15 MA and
pressure/profile scan to approach the ITER 15 MA reference (q95 ~ 3, beta_p ~ 0.65-0.70, li(3) ~ 0.85).
The docstring below describes the base setup copied from iter_baseline.py.

ITER baseline free-boundary equilibrium with TokaMaker.

Reproduces the official OpenFUSIONToolkit examples
src/examples/TokaMaker/ITER/ITER_mesh_ex.ipynb (mesh) and ITER_baseline_ex.ipynb (inverse solve),
then extracts shape parameters and saves iter_equilibrium.png and iter_results.json.
Usage: python -u iter_baseline.py <ITER_geom.json> <outdir> [plasma_dx]
"""
import sys, os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain, save_gs_mesh
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun

geom_file, outdir = sys.argv[1], sys.argv[2]
res_scale = 1.0
os.makedirs(outdir, exist_ok=True)
ITER_geom = json.load(open(geom_file))

# ---- Mesh (same as ITER_mesh_ex.ipynb) ----
plasma_dx = 0.15*res_scale; coil_dx = 0.2*res_scale; vv_dx = 0.3*res_scale; vac_dx = 0.6*res_scale
gs_mesh = gs_Domain()
gs_mesh.define_region('air', vac_dx, 'boundary')
gs_mesh.define_region('plasma', plasma_dx, 'plasma')
gs_mesh.define_region('vacuum1', vv_dx, 'vacuum', allow_xpoints=True)
gs_mesh.define_region('vacuum2', vv_dx, 'vacuum')
gs_mesh.define_region('vv1', vv_dx, 'conductor', eta=6.9E-7)
gs_mesh.define_region('vv2', vv_dx, 'conductor', eta=6.9E-7)
for key in ITER_geom['coils']:
    if not key.startswith('VS'):
        gs_mesh.define_region(key, coil_dx, 'coil')
gs_mesh.define_region('VSU', coil_dx, 'coil', coil_set='VS', nTurns=1.0)
gs_mesh.define_region('VSL', coil_dx, 'coil', coil_set='VS', nTurns=-1.0)
gs_mesh.add_polygon(np.array(ITER_geom['limiter']), 'plasma', parent_name='vacuum1')
gs_mesh.add_annulus(np.array(ITER_geom['inner_vv'][0]), 'vacuum1', np.array(ITER_geom['inner_vv'][1]), 'vv1', parent_name='vacuum2')
gs_mesh.add_annulus(np.array(ITER_geom['outer_vv'][0]), 'vacuum2', np.array(ITER_geom['outer_vv'][1]), 'vv2', parent_name='air')
for key, coil in ITER_geom['coils'].items():
    parent = 'vacuum1' if key.startswith('VS') else 'air'
    gs_mesh.add_rectangle(coil['rc'], coil['zc'], coil['w'], coil['h'], key, parent_name=parent)
mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
coil_dict = gs_mesh.get_coils(); cond_dict = gs_mesh.get_conductors()
print('MESH points', mesh_pts.shape[0], 'cells', mesh_lc.shape[0])

# ---- Equilibrium (same as ITER_baseline_ex.ipynb) ----
myOFT = OFT_env(nthreads=2)
mygs = TokaMaker(myOFT)
mygs.setup_mesh(mesh_pts, mesh_lc, mesh_reg)
mygs.setup_regions(cond_dict=cond_dict, coil_dict=coil_dict)
mygs.setup(order=2, F0=5.3*6.2)                      # B0 = 5.3 T at R0 = 6.2 m
mygs.set_coil_vsc({'VS': 1.0})
mygs.set_coil_bounds({key: [-50.E6, 50.E6] for key in mygs.coil_sets})
Ip_target = 15.6E6; P0_target = 6.2E5
mygs.set_targets(Ip=Ip_target, pax=P0_target)
isoflux_pts = np.array([[8.20, 0.41], [8.06, 1.46], [7.51, 2.62], [6.14, 3.78], [4.51, 3.02],
                        [4.26, 1.33], [4.28, 0.08], [4.49, -1.34], [7.28, -1.89], [8.00, -0.68]])
x_point = np.array([[5.125, -3.4]])
mygs.set_isoflux_constraints(np.vstack((isoflux_pts, x_point)))
mygs.set_saddle_constraints(x_point)
reg = []
for name in mygs.coil_sets:
    if name.startswith('CS1'):
        reg.append(mygs.coil_reg_term({name: 1.0}, target=0.0, weight=2.E-2))
    elif name.startswith(('CS', 'PF', 'VS')):
        reg.append(mygs.coil_reg_term({name: 1.0}, target=0.0, weight=1.E-2))
reg.append(mygs.coil_reg_term({'#VSC': 1.0}, target=0.0, weight=1.E2))
mygs.set_coil_reg(reg_terms=reg)
ffp_prof = create_power_flux_fun(40, 1.5, 2.0)
pp_prof = create_power_flux_fun(40, 4.0, 1.0)
mygs.set_profiles(ffp_prof=ffp_prof, pp_prof=pp_prof)
mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
mygs.solve()


# ---- Tuning scan (same mesh/coils/shape targets) ----
rows = []
for (fa, fg) in [(1.5, 2.0), (1.0, 1.0), (2.0, 1.0)]:
    for pax in [6.2E5, 8.0E5, 1.0E6, 1.2E6]:
        mygs.set_targets(Ip=15.0E6, pax=pax)
        mygs.set_profiles(ffp_prof=create_power_flux_fun(40, fa, fg), pp_prof=create_power_flux_fun(40, 4.0, 1.0))
        try:
            mygs.solve()
            st = mygs.get_stats(); st3 = mygs.get_stats(li_normalization='iter')
            row = dict(ffp_alpha=fa, ffp_gamma=fg, pax_kPa=pax/1e3, Ip_MA=st['Ip']/1e6, q95=float(st['q_95']),
                       beta_p=float(st['beta_pol'])/100, li_std=float(st['l_i']), li3=float(st3['l_i']),
                       beta_N=float(st['beta_n']), kappa=float(st['kappa']), delta=float(st['delta']),
                       R_geo=float(st['R_geo']), a_geo=float(st['a_geo']), diverted=bool(mygs.diverted))
        except Exception as e:
            row = dict(ffp_alpha=fa, ffp_gamma=fg, pax_kPa=pax/1e3, error=str(e)[:200])
        rows.append(row); print('ROW', json.dumps(row), flush=True)
json.dump(rows, open(os.path.join(outdir, 'iter_tune_scan.json'), 'w'), indent=1)
