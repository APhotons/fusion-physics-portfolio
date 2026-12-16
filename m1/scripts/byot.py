"""Build Your Own Tokamak (Columbia BYOT project) as a script.

Follows the Columbia Colab template cell by cell (same mesh sizes, same 0.3 m x 0.3 m PF coils,
same 4 cm vacuum vessel with eta = 6.9e-7 ohm m, same coil regularization, same isoflux weights,
same vertical stability recipe), but adds two things the notebook asks students to do by hand:
  1. automatic tuning of p_axis (for beta_p) and the FF' profile exponent (for l_i),
  2. a shaping scan that re-solves on one fixed machine.

Usage:
  python -u byot.py design <config.json> <outdir>
  python -u byot.py scan   <config.json> <outdir>
"""
import sys, os, json, copy
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
from OpenFUSIONToolkit.TokaMaker.util import create_isoflux, create_power_flux_fun

# ---- Notebook constants (cell 7, "DO NOT CHANGE") ----
plasma_dx = 0.15; coil_dx = 0.15; vv_dx = 0.15; vac_dx = 0.25


def resize_polygon(points, dx):
    """Notebook cell 4: offset a closed polygon by dx (outward for counter-clockwise points)."""
    new_points = np.empty(np.shape(points))
    n = np.shape(points)[0]
    for i in range(n):
        last = points[i-1, :]; nxt = points[(i+1) % n, :]
        par = points[i, :]-last; par /= np.linalg.norm(par)
        perp = np.array([par[1], -par[0]])
        temp = points[i, :] + perp*dx
        par_2 = nxt-points[i, :]; par_2 /= np.linalg.norm(par_2)
        perp_2 = [par_2[1], -par_2[0]]
        new_points[i, :] = temp + dx/np.dot(perp_2, par)*par + par*dx/np.dot(par_2, perp)*np.dot(par_2, par)
    return new_points


def make_vv(cfg):
    v = cfg['vv']
    if v['type'] == 'polygon':
        pts = np.array(v['points'], dtype=float)
    else:  # smooth D-shaped (or negative-D) vessel that follows the plasma at a given gap
        pts = create_isoflux(v.get('npts', 40), v['R0'], 0.0, v['a'], v['kappa'], v['delta'])
    # make counter-clockwise so the 4 cm wall is added on the outside
    x, y = pts[:, 0], pts[:, 1]
    if 0.5*np.sum(x*np.roll(y, -1)-np.roll(x, -1)*y) < 0:
        pts = pts[::-1].copy()
    return pts


def build_machine(cfg, nthreads=2):
    vv_boundary = make_vv(cfg)
    vv_outer = resize_polygon(vv_boundary, 0.04)
    coil_locs = np.array(cfg['coils'], dtype=float)
    ncoil = coil_locs.shape[0]
    mesh = gs_Domain()
    mesh.define_region('air', vac_dx, 'boundary')
    mesh.define_region('vv', vv_dx, 'conductor', eta=6.9E-7)
    mesh.define_region('plasma', plasma_dx, 'plasma')
    for i in range(1, ncoil+1):
        mesh.define_region('PF_'+str(i), coil_dx, 'coil')
    mesh.add_annulus(vv_boundary, 'plasma', vv_outer, 'vv', parent_name='air')
    for i in range(1, ncoil+1):
        mesh.add_rectangle(coil_locs[i-1, 0], coil_locs[i-1, 1], 0.3, 0.3, 'PF_'+str(i), parent_name='air')
    mesh_pts, mesh_lc, mesh_reg = mesh.build_mesh()
    coil_dict = mesh.get_coils(); cond_dict = mesh.get_conductors()
    myOFT = OFT_env(nthreads=nthreads)
    tk = TokaMaker(myOFT)
    tk.setup_mesh(mesh_pts, mesh_lc, mesh_reg)
    tk.setup_regions(cond_dict=cond_dict, coil_dict=coil_dict)
    tk.setup(order=2, F0=cfg['B0']*cfg['R0'])
    reg = [tk.coil_reg_term({name: 1.0}, target=0.0, weight=1.E-1) for name in coil_dict.keys()]
    tk.set_coil_reg(reg_terms=reg)
    info = dict(mesh_points=int(mesh_pts.shape[0]), mesh_cells=int(mesh_lc.shape[0]))
    return tk, coil_dict, vv_boundary, vv_outer, coil_locs, info


def solve_case(tk, shape, Ip, pax, ffp, pp, init=True):
    R0, a, kap, dlt = shape
    boundary_pts = create_isoflux(30, R0, 0.0, a, kap, dlt)
    tk.set_targets(Ip=Ip, pax=pax)
    tk.set_profiles(ffp_prof=create_power_flux_fun(40, ffp[0], ffp[1]),
                    pp_prof=create_power_flux_fun(40, pp[0], pp[1]))
    tk.set_isoflux_constraints(boundary_pts, weights=5*np.ones(len(boundary_pts)))
    if init:
        tk.init_psi(R0, 0.0, a, kap, dlt)
    tk.solve()
    return boundary_pts


def get_metrics(tk, coil_dict, stability=True):
    st = tk.get_stats()
    xpts, _ = tk.get_xpoints()
    cc, _ = tk.get_coil_currents()
    Ip = st['Ip']
    m = dict(Ip_MA=Ip/1e6, R_geo=float(st['R_geo']), a_geo=float(st['a_geo']),
             kappa=float(st['kappa']), kappaU=float(st['kappaU']), kappaL=float(st['kappaL']),
             delta=float(st['delta']), deltaU=float(st['deltaU']), deltaL=float(st['deltaL']),
             q0=float(st['q_0']), q95=float(st['q_95']), beta_p=float(st['beta_pol'])/100.0,
             beta_N=float(st['beta_n']), li=float(st['l_i']), volume_m3=float(st['vol']),
             Ip_centroid=[float(v) for v in st['Ip_centroid']], magnetic_axis=[float(v) for v in tk.o_point],
             diverted=bool(tk.diverted),
             xpoints=[[float(r), float(z)] for r, z in xpts] if xpts is not None else [],
             coil_currents_MA={k: float(cc[k]/1e6) for k in coil_dict.keys()})
    m['max_coil_over_Ip'] = max(abs(v) for v in m['coil_currents_MA'].values())/m['Ip_MA']
    if stability:
        try:
            eig_vals, _ = tk.eig_td(omega=-1E4, neigs=10)
            gr = -eig_vals[0, 0]
            ew, _ = tk.eig_wall()
            tw = 1.0/ew[1, 0]
            m.update(growth_rate=float(gr), wall_time=float(tw), fcp=float(gr*tw))
        except Exception as e:
            m.update(growth_rate=None, wall_time=None, fcp=None, stability_error=str(e)[:200])
    return m


def tune(tk, cfg, coil_dict, log):
    """Hit beta_p by adjusting p_axis (secant) and l_i by adjusting the FF' exponent alpha (secant)."""
    t = dict(cfg['targets']); t.update(cfg.get('shape_aim', {})); shape = (t['R0'], t['a'], t['kappa'], t['delta'])
    Ip = cfg['Ip']; pax = cfg['pax']; ffp = list(cfg['ffp']); pp = cfg['pp']
    solve_case(tk, shape, Ip, pax, ffp, pp, init=True)
    for outer in range(4):
        # beta_p is close to linear in p_axis
        for _ in range(4):
            m = get_metrics(tk, coil_dict, stability=False)
            log.append(dict(step='pax', pax=pax, ffp=list(ffp), beta_p=m['beta_p'], li=m['li'], q95=m['q95']))
            if abs(m['beta_p']-t['beta_p']) < 0.01:
                break
            pax = pax*t['beta_p']/max(m['beta_p'], 1e-3)
            solve_case(tk, shape, Ip, pax, ffp, pp, init=False)
        if 'li' not in t or abs(m['li']-t['li']) < 0.02:
            break
        # l_i: more peaked FF' (larger alpha) raises l_i; use a finite-difference slope
        a0, li0 = ffp[0], m['li']
        a1 = max(0.5, a0+0.5 if li0 < t['li'] else a0-0.5)
        solve_case(tk, shape, Ip, pax, [a1, ffp[1]], pp, init=False)
        li1 = get_metrics(tk, coil_dict, stability=False)['li']
        slope = (li1-li0)/(a1-a0) if a1 != a0 else 0.0
        a_new = a1 if abs(slope) < 1e-4 else a0+(t['li']-li0)/slope
        ffp = [float(np.clip(a_new, 0.5, 8.0)), ffp[1]]
        solve_case(tk, shape, Ip, pax, ffp, pp, init=False)
    m = get_metrics(tk, coil_dict, stability=True)
    return m, dict(pax=pax, ffp=ffp, pp=pp, Ip=Ip)


def plot_eq(tk, vv_boundary, coil_locs, boundary_pts, m, title, fname):
    fig, ax = plt.subplots(1, 1, figsize=(6.5, 7.5), constrained_layout=True)
    tk.plot_machine(fig, ax, coil_colormap='seismic', coil_symmap=True, coil_scale=1.E-6, coil_clabel=r'$I_C$ [MA]')
    tk.plot_psi(fig, ax, vacuum_nlevels=6)
    ax.plot(boundary_pts[:, 0], boundary_pts[:, 1], '+', color='tab:red', ms=8, mew=2, label='target boundary')
    for i, (r, z) in enumerate(coil_locs):
        ax.annotate(f'PF_{i+1}\n{m["coil_currents_MA"]["PF_"+str(i+1)]:+.1f} MA', (r, z), textcoords='offset points',
                    xytext=(6, 6), fontsize=7)
    if m['xpoints']:
        xp = np.array(m['xpoints'])
        ax.plot(xp[:, 0], xp[:, 1], 'x', color='magenta', ms=10, mew=2, label='X-point(s)')
    ax.set_xlabel('R (m)'); ax.set_ylabel('Z (m)'); ax.set_aspect('equal')
    ax.legend(loc='lower right', fontsize=7)
    fcp = m.get('fcp')
    ax.set_title(f"{title}\nR0={m['R_geo']:.2f} m, a={m['a_geo']:.2f} m, kappa={m['kappa']:.2f}, delta={m['delta']:+.2f}\n"
                 f"Ip={m['Ip_MA']:.1f} MA, q95={m['q95']:.2f}, beta_p={m['beta_p']:.2f}, li={m['li']:.2f}, "
                 f"max|Ic|/Ip={m['max_coil_over_Ip']:.2f}, gamma*tauW={fcp if fcp is None else round(fcp, 2)}",
                 fontsize=8)
    fig.savefig(fname, dpi=150)
    plt.close(fig)


def goals(cfg, m):
    t = cfg['targets']
    g = {
        'R0 within 5%': abs(m['R_geo']-t['R0'])/t['R0'] < 0.05,
        'a within 5%': abs(m['a_geo']-t['a'])/t['a'] < 0.05,
        'kappa within 5%': abs(m['kappa']-t['kappa'])/abs(t['kappa']) < 0.05,
        'delta within 0.05': abs(m['delta']-t['delta']) < 0.05,
        'beta_p within 0.05': abs(m['beta_p']-t['beta_p']) < 0.05,
        'li within 0.05': abs(m['li']-t['li']) < 0.05,
        '2 <= q95 <= 4': 2.0 <= m['q95'] <= 4.0,
        'max|Ic| <= 2 Ip': m['max_coil_over_Ip'] <= 2.0,
        'gamma*tauW < 2': (m.get('fcp') is not None) and (0 <= m['fcp'] < 2.0),
    }
    return {k: bool(v) for k, v in g.items()}


def main():
    mode, cfg_file, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    cfg = json.load(open(cfg_file)); os.makedirs(outdir, exist_ok=True)
    tk, coil_dict, vv_boundary, vv_outer, coil_locs, info = build_machine(cfg)
    name = cfg['name']
    if mode == 'design':
        log = []
        m, used = tune(tk, cfg, coil_dict, log)
        t = cfg['targets']
        bpts = create_isoflux(30, t['R0'], 0.0, t['a'], t['kappa'], t['delta'])
        g = goals(cfg, m)
        out = dict(name=name, config=cfg, mesh=info, settings_used=used, metrics=m, goals_met=g,
                   n_goals_met=int(sum(g.values())), tuning_log=log)
        json.dump(out, open(os.path.join(outdir, name+'_results.json'), 'w'), indent=1)
        plot_eq(tk, vv_boundary, coil_locs, bpts, m, cfg.get('title', name), os.path.join(outdir, name+'.png'))
        print('RESULT', json.dumps(dict(metrics={k: v for k, v in m.items() if k != 'coil_currents_MA'}, goals=g, used=used)))
    elif mode == 'scan':
        rows = []
        t = cfg['targets']
        for kap in cfg['scan']['kappa']:
            for dlt in cfg['scan']['delta']:
                shape = (t['R0'], t['a'], kap, dlt)
                row = dict(kappa_target=kap, delta_target=dlt)
                try:
                    solve_case(tk, shape, cfg['Ip'], cfg['pax'], cfg['ffp'], cfg['pp'], init=True)
                    m = get_metrics(tk, coil_dict, stability=True)
                    row.update(m)
                except Exception as e:
                    row['error'] = str(e)[:200]
                rows.append(row)
                print('ROW', json.dumps({k: v for k, v in row.items() if k not in ('coil_currents_MA',)}), flush=True)
        json.dump(dict(name=name, config=cfg, mesh=info, rows=rows), open(os.path.join(outdir, name+'_scan.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
