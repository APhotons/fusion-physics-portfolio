"""ITER baseline free-boundary equilibrium with TokaMaker.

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
res_scale = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0   # 1.0 = official resolution, 0.5 = 2x finer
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

# ---- Analysis ----
mygs.print_info()
st = mygs.get_stats()
st_iter = mygs.get_stats(li_normalization='iter')
st_mid = mygs.get_stats(geom_type='mid')
xpts, _ = mygs.get_xpoints()
coil_currents, _ = mygs.get_coil_currents()
print('X-points (R,Z):', xpts)
print('Coil currents [MA]:', {k: round(v/1e6, 3) for k, v in coil_currents.items()})
# q95 surface shape (95% flux) for comparison with ITER kappa95 / delta95
_, qv, _, _, rb95, zb95 = mygs.get_q(np.array([0.95]), compute_geo=True)
kappa95 = (zb95[1,1]-zb95[0,1])/(rb95[1,0]-rb95[0,0])
Rg95 = (rb95[1,0]+rb95[0,0])/2; a95 = (rb95[1,0]-rb95[0,0])/2
deltaU95 = (Rg95 - zb95[1,0])/a95; deltaL95 = (Rg95 - zb95[0,0])/a95
# Vertical stability: the notebook's eig_td/eig_wall recipe returned the shift value (-1e4) for this
# ITER model (no converged unstable mode with the VSC circuit active), so it is not reported here.
growth_rate = tau_w = fcp = None

def f(x): return None if x is None else float(x)
active = xpts[-1, :]
res = {
    'case': 'ITER baseline (official OFT example geometry, L-mode-like profiles)',
    'mesh_points': int(mesh_pts.shape[0]), 'mesh_cells': int(mesh_lc.shape[0]), 'res_scale': res_scale,
    'Ip_MA': st['Ip']/1e6, 'Ip_centroid_m': [float(v) for v in st['Ip_centroid']],
    'magnetic_axis_m': [float(v) for v in mygs.o_point],
    'R_geo_m': f(st['R_geo']), 'a_geo_m': f(st['a_geo']), 'aspect_ratio': f(st['R_geo']/st['a_geo']),
    'R_geo_mid_m': f(st_mid['R_geo']), 'a_geo_mid_m': f(st_mid['a_geo']),
    'kappa_sep': f(st['kappa']), 'kappaU': f(st['kappaU']), 'kappaL': f(st['kappaL']),
    'delta_sep': f(st['delta']), 'deltaU': f(st['deltaU']), 'deltaL': f(st['deltaL']),
    'kappa95': f(kappa95), 'delta95_avg': f((deltaU95+deltaL95)/2), 'deltaU95': f(deltaU95), 'deltaL95': f(deltaL95),
    'q0': f(st['q_0']), 'q95': f(st['q_95']),
    'beta_pol_pct': f(st['beta_pol']), 'beta_tor_pct': f(st['beta_tor']), 'beta_N': f(st['beta_n']),
    'li_std': f(st['l_i']), 'li3_iter': f(st_iter['l_i']),
    'volume_m3': f(st['vol']), 'W_MHD_MJ': f(st['W_MHD']/1e6), 'P_axis_kPa': f(st['P_ax']/1e3),
    'xpoints_RZ': [[float(a), float(b)] for a, b in xpts], 'active_xpoint_RZ': [float(active[0]), float(active[1])],
    'xpoint_target_RZ': [5.125, -3.4],
    'diverted': bool(mygs.diverted),
    'coil_currents_MA': {k: float(v/1e6) for k, v in coil_currents.items()},
    'vertical_growth_rate_per_s': f(growth_rate), 'wall_time_s': f(tau_w), 'feedback_capability_param': f(fcp),
}
json.dump(res, open(os.path.join(outdir, 'iter_results.json'), 'w'), indent=2)
print(json.dumps(res, indent=2))

# ---- Figure ----
fig, ax = plt.subplots(1, 1, figsize=(6.5, 8), constrained_layout=True)
mygs.plot_machine(fig, ax, coil_colormap='seismic', coil_symmap=True, coil_scale=1.E-6, coil_clabel=r'$I_C$ [MA]')
mygs.plot_psi(fig, ax, xpoint_color='k', vacuum_nlevels=4)
mygs.plot_constraints(fig, ax, isoflux_color='tab:red', isoflux_marker='o')
ax.plot(active[0], active[1], 'x', color='magenta', ms=12, mew=3, label=f'X-point ({active[0]:.2f}, {active[1]:.2f}) m')
ax.set_xlim(0, 13); ax.set_ylim(-9, 9)
ax.set_xlabel('R (m)'); ax.set_ylabel('Z (m)')
ax.set_title(f"ITER baseline, TokaMaker free-boundary\nIp={st['Ip']/1e6:.1f} MA, R0={st['R_geo']:.2f} m, a={st['a_geo']:.2f} m, "
             f"kappa={st['kappa']:.2f}, delta={st['delta']:.2f}\nq95={st['q_95']:.2f}, beta_p={st['beta_pol']/100:.2f}, li={st['l_i']:.2f}",
             fontsize=9)
ax.legend(loc='lower right', fontsize=8)
fig.savefig(os.path.join(outdir, 'iter_equilibrium.png'), dpi=150)
print('saved figure')
