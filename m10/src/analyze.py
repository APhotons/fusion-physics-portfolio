"""analyze.py : turn the orbit runs into results.json and the figures."""
import sys, os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import alphas as A

OUT = A.OUT
plt.rcParams.update({'font.size': 11, 'axes.facecolor': 'white', 'figure.facecolor': 'white',
                     'savefig.facecolor': 'white', 'axes.grid': True, 'grid.alpha': 0.3})
COL = {'sparc': '#c0392b', 'iter': '#1f5fa8'}
LAB = {'sparc': 'SPARC-target v32 (12.2 T, 1.8 m, 8.7 MA)', 'iter': 'ITER-like M2 (5.3 T, 6.2 m, 15 MA)'}


def source(x):
    """Assumed alpha birth rate per unit volume: S proportional to (1 - psiN)^2."""
    return (1.0 - x) ** 2


def weighted_total(f, psiN, floss, prof):
    x, V = A.volume_profile(f, 80)
    xm = 0.5 * (x[1:] + x[:-1]); dV = np.diff(V)
    fl = np.interp(xm, psiN, floss)                 # held flat outside [0.05, 0.9]
    w = prof(xm) * dV
    beyond = float(w[xm > 0.9].sum() / w.sum())
    return float((fl * w).sum() / w.sum()), beyond


def theory_midplane(f, psiN):
    """Simple trapped-orbit estimate at the outboard midplane.
    P_phi conservation: the two legs of a banana differ in flux by dpsi = 2 m R |v_par| / Q.
    A trapped alpha whose outward leg lands at psiN + dpsi/psi_axis >= 1 is lost.
    lambda_c = sqrt(1 - B_birth / B_max(surface)) separates trapped and passing.
    Lost fraction (lambda uniform on -1..1, one sign of v_par drifts outward) = (lc - lmin)/2."""
    out = []
    for s in psiN:
        R = float(f.outboard_R(s)[0]); Z = f.Z_axis
        Bb = f.Bmag(np.array([R]), np.array([Z]))[0]
        th, r, Rs, Zs = f.trace_surface(s, 512)
        Bmax = f.Bmag(Rs, Zs).max()
        lc = np.sqrt(1 - Bb / Bmax)
        lmin = (1 - s) * Q_ * abs(f.psi_axis) / (2 * A.M * R * A.V_ALPHA)
        # q rho / sqrt(eps) scaling vs distance to the LCFS along the midplane
        R_lcfs = float(f.outboard_R(0.99999)[0])
        eps = (R - f.R_axis) / f.R_axis
        rho = A.M * A.V_ALPHA / (Q_ * Bb)
        qs = float(np.interp(s, f.d['xq'], f.d['q']))
        out.append(dict(psiN=s, R=R, lambda_c=float(lc), lambda_min=float(lmin),
                        f_loss_theory=float(max(lc - lmin, 0) / 2),
                        width_q_rho_sqrt_eps_m=float(qs * rho / np.sqrt(eps)),
                        dist_to_lcfs_m=float(R_lcfs - R), rho_alpha_m=float(rho), q=qs))
    return out


Q_ = A.Q


def surf_stats(g, key_t, has_wall):
    """Volume-weighted loss fraction per birth surface (main set) and outboard-midplane fraction."""
    res = []
    for s in A.PSIN_BIRTH:
        m = (np.isclose(g['psiN'], s)) & (g['midset'] == 0)
        mm = (np.isclose(g['psiN'], s)) & (g['midset'] == 1)
        lost = np.isfinite(g[key_t])
        row = dict(psiN=s, f_lcfs=float((g['w'][m] * lost[m]).sum() / g['w'][m].sum()),
                   f_lcfs_midplane=float(lost[mm].mean()),
                   n_main=int(m.sum()), n_mid=int(mm.sum()))
        if has_wall:
            lw = np.isfinite(g['t_wall'])
            row['f_wall'] = float((g['w'][m] * lw[m]).sum() / g['w'][m].sum())
            row['f_wall_midplane'] = float(lw[mm].mean())
        # binomial standard error with effective sample size
        w = g['w'][m] / g['w'][m].sum(); neff = 1 / np.sum(w ** 2)
        row['stderr_lcfs'] = float(np.sqrt(row['f_lcfs'] * (1 - row['f_lcfs']) / neff))
        res.append(row)
    return res


def main():
    results = dict(question='Prompt (first-orbit) loss of 3.5 MeV alphas: SPARC-target v32 vs Module 2 ITER-like',
                   alpha=dict(E_MeV=3.5, v_m_s=float(A.V_ALPHA)),
                   birth_profile_assumed='S(psiN) per unit volume proportional to (1 - psiN)^2; flat profile also reported',
                   machines={})
    G = {}; F = {}
    for mname in ('sparc', 'iter'):
        f = A.load(mname); F[mname] = f
        g = dict(np.load(os.path.join(OUT, f'gc_{mname}.npz'))); G[mname] = g
        rows = surf_stats(g, 't_lcfs', f.has_wall)
        x = np.array([r['psiN'] for r in rows]); fl = np.array([r['f_lcfs'] for r in rows])
        tot, beyond = weighted_total(f, x, fl, source)
        tot_flat, beyond_flat = weighted_total(f, x, fl, lambda s: np.ones_like(s))
        m = {'rows': rows, 'total_peaked_lcfs': tot, 'total_flat_lcfs': tot_flat,
             'birth_weight_beyond_psiN0.9_peaked': beyond, 'birth_weight_beyond_psiN0.9_flat': beyond_flat}
        if f.has_wall:
            fw = np.array([r['f_wall'] for r in rows])
            m['total_peaked_wall'] = weighted_total(f, x, fw, source)[0]
            m['total_flat_wall'] = weighted_total(f, x, fw, lambda s: np.ones_like(s))[0]
        lost = np.isfinite(g['t_lcfs'])
        conf = ~lost
        m['gc'] = dict(n=int(lost.size), t_max_us=float(g['t_max']) * 1e6, dt_ns=float(g['dt']) * 1e9,
                       wall_s=float(g['wall_s']),
                       energy_rel_err_max=float(g['dE_max'].max()),
                       pphi_err_max_over_Qpsi_axis=float(g['dP_max'].max()),
                       confined_completed_first_orbit=float(g['completed'][conf].mean()),
                       median_loss_time_us=float(np.nanmedian(g['t_lcfs']) * 1e6),
                       p90_loss_time_us=float(np.nanpercentile(g['t_lcfs'], 90) * 1e6))
        m['theory_midplane'] = theory_midplane(f, A.PSIN_BIRTH)
        # which sign of lambda is lost at the midplane
        mm = g['midset'] == 1
        m['midplane_lost_by_sign'] = dict(lam_pos=int((lost & mm & (g['lam'] > 0)).sum()),
                                          lam_neg=int((lost & mm & (g['lam'] < 0)).sum()))
        # q95 and field checks
        m['q95_check'] = json.load(open(os.path.join(OUT, f'q95_{mname}.json')))
        # dt convergence
        p = os.path.join(OUT, f'gc_{mname}sub_half.npz')
        if os.path.exists(p):
            a = np.load(p); sm = g['midset'] == 1
            la, lb = np.isfinite(a['t_lcfs']), np.isfinite(g['t_lcfs'][sm])
            m['dt_check'] = dict(dt_ref_ns=float(g['dt']) * 1e9, dt_half_ns=float(a['dt']) * 1e9,
                                 n=int(la.size), lost_ref=int(lb.sum()), lost_half=int(la.sum()),
                                 classification_disagreements=int((la != lb).sum()))
        # full orbit comparison
        p = os.path.join(OUT, f'fo_{mname}.npz')
        if os.path.exists(p):
            fo = np.load(p)
            lf = np.isfinite(fo['t_lcfs'])
            comp = []
            for s in (0.3, 0.6, 0.8):
                sel = np.isclose(fo['psiN'], s)
                gsel = np.isclose(g['psiN'], s) & (g['midset'] == 0) & (g['itheta'] == 0)
                lam_g = g['lam'][gsel]; lost_g = lost[gsel]
                # GC verdict for each FO particle (same pitch grid)
                gv = np.array([lost_g[np.argmin(abs(lam_g - l))] for l in fo['lam'][sel]])
                row = dict(psiN=s, n=int(sel.sum()), f_fo_lcfs=float(lf[sel].mean()), f_gc_lcfs=float(lost_g.mean()),
                           per_particle_agreement=float((gv == lf[sel]).mean()))
                if f.has_wall:
                    row['f_fo_wall'] = float(np.isfinite(fo['t_wall'][sel]).mean())
                    row['f_gc_wall'] = float(np.isfinite(g['t_wall'][gsel]).mean())
                comp.append(row)
            m['full_orbit_vs_gc'] = dict(rows=comp, dt_ns=float(fo['dt']) * 1e9, t_max_us=float(fo['t_max']) * 1e6,
                                         energy_rel_err_max=float(fo['dE_max'].max()),
                                         born_outside_lcfs=int(fo['born_outside'].sum()), wall_s=float(fo['wall_s']))
        results['machines'][mname] = m
    fc = os.path.join(OUT, 'sparc_field_check.json')
    results['sparc_field_vs_tokamaker'] = json.load(open(fc))
    json.dump(results, open(os.path.join(OUT, 'results.json'), 'w'), indent=1)
    figures(results, G, F)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk.startswith('total') or kk == 'gc'}
                      for k, v in results['machines'].items()}, indent=1))


def figures(res, G, F):
    # Fig 1: loss fraction vs birth psiN
    fig, ax = plt.subplots(figsize=(6.4, 4.8), dpi=150)
    for mname in ('sparc', 'iter'):
        rows = res['machines'][mname]['rows']
        x = [r['psiN'] for r in rows]
        y = np.array([r['f_lcfs'] for r in rows]) * 100; e = np.array([r['stderr_lcfs'] for r in rows]) * 100
        ax.errorbar(x, y, yerr=e, color=COL[mname], marker='o', lw=2, capsize=3, label=LAB[mname] + ', surface avg')
        ym = [r['f_lcfs_midplane'] * 100 for r in rows]
        ax.plot(x, ym, color=COL[mname], ls='--', marker='s', mfc='white', lw=1.5, label='outboard midplane births')
        th = res['machines'][mname]['theory_midplane']
        ax.plot([t['psiN'] for t in th], [t['f_loss_theory'] * 100 for t in th], color=COL[mname], ls=':', lw=2,
                label='simple banana estimate (midplane)')
    ax.set_xlabel('birth position psiN (0 = axis, 1 = edge)')
    ax.set_ylabel('alphas lost across LCFS (%)')
    ax.set_title('Prompt loss of 3.5 MeV alphas vs birth surface', fontsize=11)
    ax.legend(fontsize=7.5, loc='upper left')
    ax.set_xlim(0, 1); ax.set_ylim(bottom=0)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig1_loss_vs_psiN.png'), dpi=150); plt.close(fig)

    # Fig 2: orbits in the two cross-sections (same scale per panel, normalized)
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 5.0), dpi=150)
    for ax, mname in zip(axs, ('sparc', 'iter')):
        f = F[mname]; g = G[mname]
        ax.plot(f.Rb, f.Zb, 'k-', lw=1.5, label='LCFS')
        if f.has_wall:
            ax.plot(np.r_[f.d['wall_R'], f.d['wall_R'][0]], np.r_[f.d['wall_Z'], f.d['wall_Z'][0]], color='0.5', lw=2, label='vessel wall')
        # recompute a few orbits for display: one lost and one confined trapped at psiN 0.6 midplane
        sel = (np.isclose(g['psiN'], 0.6)) & (g['midset'] == 1)
        idx = np.where(sel)[0]
        lost = np.isfinite(g['t_lcfs'][idx])
        pick = []
        if lost.any(): pick.append(idx[lost][np.argmin(abs(g['lam'][idx[lost]]))])
        conf = idx[~lost & g['trapped_flag'][idx]]
        if conf.size: pick.append(conf[np.argmin(abs(g['lam'][conf]))])
        for j, c in zip(pick, ('tab:orange', 'tab:green')):
            tr = trace_one(f, g['R'][j], g['Z'][j], g['lam'][j], g['t_max'], g['dt'])
            st = 'lost' if np.isfinite(g['t_lcfs'][j]) else 'confined'
            ax.plot(tr[0], tr[1], color=c, lw=1.2, label=f'GC orbit, v_par/v={g["lam"][j]:+.2f} ({st})')
        ax.plot(f.R_axis, f.Z_axis, 'k+', ms=8)
        ax.set_aspect('equal'); ax.set_xlabel('R (m)'); ax.set_ylabel('Z (m)')
        ax.set_title(('SPARC-target v32' if mname == 'sparc' else 'ITER-like (Module 2)') + '\nbirth psiN 0.6, outboard midplane', fontsize=9.5)
        ax.legend(fontsize=6.5, loc='lower center', bbox_to_anchor=(0.5, -0.42))
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig2_orbits.png'), dpi=150); plt.close(fig)

    # Fig 3: cumulative loss vs time (birth-profile weighted) and FO vs GC
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.8), dpi=150)
    ax = axs[0]
    for mname in ('sparc', 'iter'):
        g = G[mname]; m = g['midset'] == 0
        # weight each particle by its surface weight times the peaked source density weight of its surface
        f = F[mname]; x, V = A.volume_profile(f, 80)
        dVdx = np.gradient(V, x)
        sw = {s: source(s) * np.interp(s, x, dVdx) for s in A.PSIN_BIRTH}
        w = g['w'][m] * np.array([sw[s] for s in g['psiN'][m]]); w /= w.sum()
        t = g['t_lcfs'][m]; o = np.argsort(np.nan_to_num(t, nan=np.inf))
        tt = t[o]; cw = np.cumsum(w[o]); ok = np.isfinite(tt)
        ax.step(np.r_[0, tt[ok] * 1e6, g['t_max'] * 1e6], np.r_[0, cw[ok], cw[ok][-1] if ok.any() else 0] * 100,
                where='post', color=COL[mname], lw=2, label='SPARC v32' if mname == 'sparc' else 'ITER-like')
    ax.set_xscale('log'); ax.set_xlabel('time after birth (us)'); ax.set_ylabel('cumulative loss (%)')
    ax.set_title('Losses happen in the first orbit', fontsize=10); ax.legend(fontsize=8)
    ax = axs[1]
    for mname in ('sparc', 'iter'):
        fr = res['machines'][mname].get('full_orbit_vs_gc')
        if not fr: continue
        x = [r['psiN'] for r in fr['rows']]
        ax.plot(x, [r['f_gc_lcfs'] * 100 for r in fr['rows']], color=COL[mname], marker='o', lw=2, label=('SPARC' if mname == 'sparc' else 'ITER') + ' guiding center')
        ax.plot(x, [r['f_fo_lcfs'] * 100 for r in fr['rows']], color=COL[mname], marker='^', ls='--', mfc='white', lw=1.5, label=('SPARC' if mname == 'sparc' else 'ITER') + ' full orbit')
    ax.set_xlabel('birth psiN (outboard midplane)'); ax.set_ylabel('lost across LCFS (%)')
    ax.set_title('Full orbit vs guiding center', fontsize=10); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig3_time_and_fullorbit.png'), dpi=150); plt.close(fig)


def trace_one(f, R, Z, lam, t_max, dt):
    """Re-run one guiding center (for plotting) until it leaves the LCFS or t_max."""
    from orbits import gc_rhs
    R = np.array([R]); Z = np.array([Z]); vp = np.array([lam * A.V_ALPHA])
    B = f.Bmag(R, Z); mu = A.M * (A.V_ALPHA ** 2 - vp ** 2) / (2 * B)
    Rs, Zs = [R[0]], [Z[0]]; h = dt
    for n in range(int(t_max / dt)):
        k1 = gc_rhs(f, R, Z, vp, mu, A.M, A.Q)
        k2 = gc_rhs(f, R + .5 * h * k1[0], Z + .5 * h * k1[2], vp + .5 * h * k1[3], mu, A.M, A.Q)
        k3 = gc_rhs(f, R + .5 * h * k2[0], Z + .5 * h * k2[2], vp + .5 * h * k2[3], mu, A.M, A.Q)
        k4 = gc_rhs(f, R + h * k3[0], Z + h * k3[2], vp + h * k3[3], mu, A.M, A.Q)
        R = R + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); Z = Z + h / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        vp = vp + h / 6 * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        Rs.append(R[0]); Zs.append(Z[0])
        if A.outside_lcfs(f, R, Z)[0] or n > 6000:
            break
    return np.array(Rs), np.array(Zs)


if __name__ == '__main__':
    main()
