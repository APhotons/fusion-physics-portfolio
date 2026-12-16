"""make_ripple.py : results_ripple.json and figures for the ripple extension of Module 10."""
import os, sys, json, glob
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from alphas import load
OUT = os.path.join(os.path.dirname(HERE), 'out')
FIG = os.path.join(os.path.dirname(HERE), 'figs'); os.makedirs(FIG, exist_ok=True)
NC = 18
C1, C2, GR = '#257de0', '#f47230', '#8a8a8a'
SEQ = {0.001: '#c9dcf5', 0.003: '#9cc0ee', 0.005: '#6aa1e6', 0.01: '#257de0', 0.02: '#0b3f80'}
NAME = {'sparc': 'SPARC-target v32', 'iter': 'ITER-like'}
plt.rcParams.update({'font.size': 12, 'axes.edgecolor': '#c2c2c2', 'axes.grid': True, 'grid.color': '#e7e7e7',
                     'axes.spines.top': False, 'axes.spines.right': False, 'figure.facecolor': 'white',
                     'legend.frameon': False})


def J(p):
    p = os.path.join(OUT, p)
    return json.load(open(p)) if os.path.exists(p) else None


def scan_npz(mach, tag, d0):
    p = os.path.join(OUT, f'scan_{mach}_{tag}_{d0}.npz')
    return dict(np.load(p)) if os.path.exists(p) else None


def wst(x, w):
    x = x.astype(float); w = w / w.sum(); p = float(np.sum(w * x))
    return p, float(np.sqrt(np.sum(w ** 2 * (x - p) ** 2)))


def scan_merged(mach, d0, tags=None):
    """Concatenate the batches (main, main2) that have this delta0."""
    parts, used = [], []
    for t in (tags or ('main', 'main2')):
        a = scan_npz(mach, t, d0)
        if a is not None:
            parts.append(a); used.append(t)
    out = {k: np.concatenate([p[k] for p in parts]) for k in ('R', 'Z', 'psiN', 'lam', 'phi0', 't', 'dE')}
    out['tags'] = used
    return out


def main():
    chk = J('ripple_checks.json')
    res = dict(question='Extra 3.5 MeV alpha loss from toroidal-field ripple of N = 18 TF coils, SPARC-target v32 vs ITER-like',
               ripple_model=dict(form='B_rip = grad[(F_edge delta0 / N) (R/R_out)^N sin(N phi)] (vacuum harmonic, div B = 0, curl B = 0)',
                                 delta_of_R='delta(R) = delta0 (R/R_out)^N, about delta0 exp((R - R_out)/w) with w = R_out/N',
                                 N=NC, delta0_meaning='ripple (Bmax-Bmin)/(Bmax+Bmin) of B_phi at the outboard-midplane LCFS',
                                 R_out_m={m: chk[m]['R_out_m'] for m in chk}, w_m={m: chk[m]['w_equiv_m'] for m in chk},
                                 no_Z_dependence='delta depends on R only (no increase toward the TF-coil legs off the midplane)'),
               validation={}, scans={}, gwb={}, bounce={})
    for m in ('sparc', 'iter'):
        v = J(f'val0_{m}.json')
        if v:
            res['validation'][f'delta0_zero_same_4320_births_{m}'] = v
        b = J(f'bounce_{m}.json')
        if b:
            res['bounce'][m] = b
        c = chk[m]
        res['validation'][f'field_{m}'] = {k: c[k] for k in c if k.startswith('ripple_') and k != 'ripple_wells' or k == 'divB_max_T_per_m'}
        res['validation'][f'ripple_wells_{m}'] = c['ripple_wells']
        res['gwb'][m] = dict(formula=c['gwb']['formula'], source=c['gwb']['source'], onset=c['gwb']['onset'])
    for p in ('scan_sparc_dt4.json', 'scan_sparc_dt8.json'):
        if J(p):
            res['validation']['timestep_' + p[11:14]] = J(p)['runs']
    for m in ('sparc', 'iter'):
        sc = J(f'scan_{m}_main.json')
        if not sc:
            continue
        inner = J(f'scan_{m}_inner.json')
        tags = [t for t in ('main', 'main2') if J(f'scan_{m}_{t}.json')]
        rows = []
        base = scan_merged(m, 0.0)
        for d0 in sorted({float(k) for t in tags for k in J(f'scan_{m}_{t}.json')['runs']}):
            a = scan_merged(m, d0)
            lost = np.isfinite(a['t']); s = a['psiN']; w = (1 - s) ** 2
            pp, sep = wst(lost, w); pf, sef = wst(lost, np.ones_like(s))
            sh_p, sh_f = sc['share_peaked'], sc['share_flat']
            row = dict(delta0_pct=100 * d0, n=int(lost.size), batches=a['tags'], n_lost=int(lost.sum()),
                       loss_peaked_pct=100 * pp * sh_p, loss_peaked_se_pct=100 * sep * sh_p,
                       loss_flat_pct=100 * pf * sh_f, loss_flat_se_pct=100 * sef * sh_f,
                       dE_max=float(a['dE'].max()), dE_median=float(np.median(a['dE'])))
            b = scan_merged(m, 0.0, a['tags'])
            lb = np.isfinite(b['t']); dl = lost.astype(float) - lb
            ex, exse = wst(dl, w); exf, exfse = wst(dl, np.ones_like(s))
            row.update(ripple_extra_peaked_pct=100 * ex * sh_p, ripple_extra_peaked_se_pct=100 * exse * sh_p,
                       ripple_extra_flat_pct=100 * exf * sh_f, ripple_extra_flat_se_pct=100 * exfse * sh_f,
                       n_extra=int(np.sum(dl > 0)), n_saved=int(np.sum(dl < 0)))
            # combined estimator: delta0 = 0 loss from all batches + paired ripple-induced extra
            ball = scan_merged(m, 0.0); l0, se0 = wst(np.isfinite(ball['t']), (1 - ball['psiN']) ** 2)
            row['loss_peaked_direct_pct'] = row['loss_peaked_pct']; row['loss_peaked_direct_se_pct'] = row['loss_peaked_se_pct']
            row['loss_peaked_pct'] = 100 * l0 * sh_p + row['ripple_extra_peaked_pct']
            row['loss_peaked_se_pct'] = float(np.hypot(100 * se0 * sh_p, row['ripple_extra_peaked_se_pct']))
            late = lost & ~lb
            row['ripple_loss_time_median_ms'] = float(np.median(a['t'][late]) * 1e3) if late.any() else None
            row['ripple_lost_birth_psiN_min'] = float(s[late].min()) if late.any() else None
            row['ripple_lost_abs_pitch_max'] = float(np.abs(a['lam'][late]).max()) if late.any() else None
            tt = np.array([0.1, 0.3, 1.0, 2.0, 3.0, 6.0]) * 1e-3
            tt = tt[tt <= sc['t_max_ms'] * 1e-3 + 1e-12]
            row['extra_lost_by_t'] = {f'{x*1e3:g}ms': int(np.sum(late & (a['t'] <= x))) for x in tt}
            if inner and str(d0) in inner['runs']:
                ir = inner['runs'][str(d0)]
                row['inner_region_psiN'] = [inner['psiN_lo'], inner['psiN_hi']]
                row['inner_n'] = inner['N']; row['inner_n_lost'] = ir['n_lost']
                row['inner_loss_peaked_pct'] = 100 * ir['total_peaked']; row['inner_loss_peaked_se_pct'] = 100 * ir['total_peaked_se']
                row['ripple_extra_peaked_incl_inner_pct'] = row['ripple_extra_peaked_pct'] + 100 * ir['total_peaked']
                row['ripple_extra_peaked_incl_inner_se_pct'] = float(np.hypot(row['ripple_extra_peaked_se_pct'], 100 * ir['total_peaked_se']))
                row['loss_peaked_incl_inner_pct'] = row['loss_peaked_pct'] + 100 * ir['total_peaked']
            rows.append(row)
        res['scans'][m] = dict(births=f"uniform in volume in psiN [{sc['psiN_lo']}, {sc['psiN_hi']}), isotropic pitch, random phi; "
                               'same births for every delta0 within a batch', batches={t: J(f'scan_{m}_{t}.json')['N'] for t in tags},
                               seeds={t: J(f'scan_{m}_{t}.json')['seed'] for t in tags}, t_follow_ms=sc['t_max_ms'],
                               dt_ns=sc['dt_ns'], share_of_births_in_region_peaked=sc['share_peaked'],
                               share_of_births_in_region_flat=sc['share_flat'], rows=rows,
                               inner_check=inner,
                               note='births inside the region are assumed lost at the delta0 = 0 rate (zero for SPARC inside psiN 0.5, from the 4320-alpha run); inner_check tests this at the largest ripple')
        res['gwb'][m]['banana_tip_test'] = {t: J(f'gwb_tips_{m}_{t}.json') for t in tags if J(f'gwb_tips_{m}_{t}.json')}
        rc = J(f'recheck_{m}_main_0.02.json')
        if rc:
            res['validation'][f'timestep_recheck_{m}'] = rc
    json.dump(res, open(os.path.join(OUT, 'results_ripple.json'), 'w'), indent=1, default=float)
    figs(res, chk)
    return res


def figs(res, chk):
    # ---------------- fig 6: loss vs ripple
    fig, axs = plt.subplots(2, 1, figsize=(7, 9))
    ax = axs[0]
    for m, col, mk in (('sparc', C1, 'o'), ('iter', C2, 's')):
        if m not in res['scans']:
            continue
        rows = res['scans'][m]['rows']
        x = np.array([r['delta0_pct'] for r in rows]); y = np.array([r['loss_peaked_pct'] for r in rows])
        e = np.array([r['loss_peaked_se_pct'] for r in rows])
        ax.errorbar(x, y, e, color=col, marker=mk, ms=8, lw=2, capsize=4, label=NAME[m])
        ax.annotate(f'{y[-1]:.2f}%', (x[-1], y[-1]), textcoords='offset points', xytext=(-10, -4), ha='right', va='top', fontsize=11)
        for r in rows:
            if 'loss_peaked_incl_inner_pct' in r:
                yi = r['loss_peaked_incl_inner_pct']
                ax.errorbar([r['delta0_pct']], [yi], [r['ripple_extra_peaked_incl_inner_se_pct']], color=col, marker=mk,
                            mfc='white', ms=8, lw=1.5, capsize=4, ls='none',
                            label=f'{NAME[m]} incl. psiN 0.2-0.5 births (2% only)')
                ax.annotate(f'{yi:.2f}%', (r['delta0_pct'], yi), textcoords='offset points', xytext=(-10, 6), ha='right', va='bottom', fontsize=11)
    ax.set_xlabel('Edge ripple delta0 at outboard separatrix (%)')
    ax.set_ylabel('Alphas lost, peaked births (%)')
    t_s = res['scans'].get('sparc', {}).get('t_follow_ms'); t_i = res['scans'].get('iter', {}).get('t_follow_ms')
    ax.set_title(f'Total loss (prompt + ripple) within the follow time\nSPARC {t_s:g} ms, ITER-like {t_i:g} ms; error bars 1 s.e.', fontsize=12)
    ax.legend(loc='upper left', fontsize=10); ax.set_ylim(0, 2.0)
    ax = axs[1]
    m = 'sparc'
    sc = J('scan_sparc_main.json')
    if sc:
        tgrid = np.linspace(0, sc['t_max_ms'], 300)
        for row in res['scans']['sparc']['rows']:
            d0 = round(row['delta0_pct'] / 100, 6)
            if d0 == 0:
                continue
            a = scan_merged(m, d0); lb = np.isfinite(scan_merged(m, 0.0, a['tags'])['t'])
            late = np.isfinite(a['t']) & ~lb
            y = [100 * np.sum(late & (a['t'] * 1e3 <= tt)) / a['t'].size for tt in tgrid]
            ax.plot(tgrid, y, color=SEQ.get(d0, GR), lw=2, label=f'{100*d0:g}%')
        ax.set_xlabel('Time after birth (ms)'); ax.set_ylabel('Ripple-induced loss,\nbirths at psiN 0.5-1 (%)')
        ax.set_title('SPARC v32: when the ripple-induced losses happen', fontsize=12)
        ax.legend(title='delta0', loc='center right', fontsize=10, ncol=2)
        ax.set_ylim(bottom=0)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'fig6_ripple_loss_vs_delta.png'), dpi=130); plt.close(fig)

    # ---------------- fig 7: where lost alphas start
    sc = J('scan_sparc_main.json')
    if sc:
        f = load('sparc'); g = chk['sparc']['gwb']
        s_g = np.array(g['psiN']); dG = np.array(g['delta_GWB'])
        dsh = max(float(k) for k in sc['runs'])
        a = scan_merged('sparc', dsh); la = np.isfinite(a['t']); lb = np.isfinite(scan_merged('sparc', 0.0, a['tags'])['t'])
        fig, axs = plt.subplots(1, 2, figsize=(10, 6.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
        ax = axs[0]
        ax.plot(f.Rb, f.Zb, color='#555555', lw=1.5)
        if f.has_wall:
            ax.plot(f.d['wall_R'], f.d['wall_Z'], color='#bbbbbb', lw=1)
        Rg = np.linspace(f.Rb.min(), f.Rb.max(), 300); Zg = np.linspace(f.Zb.min(), f.Zb.max(), 400)
        RR, ZZ = np.meshgrid(Rg, Zg); S = f.psiN(RR.ravel(), ZZ.ravel()).reshape(RR.shape)
        R_out = chk['sparc']['R_out_m']
        for d0, ls in ((0.01, '--'), (0.02, '-')):
            ratio = d0 * (RR / R_out) ** NC / np.interp(S, s_g, dG)
            ratio[(S >= 1) | (ZZ > f.Zlcfs_max) | (ZZ < f.Zlcfs_min)] = np.nan
            ax.contour(RR, ZZ, ratio, [1.0], colors=[C1], linestyles=[ls], linewidths=2)
            ax.plot([], [], ls, color=C1, lw=2, label=f'GWB boundary, delta0 {100*d0:g}%')
        # lowest ripple at which each alpha is lost (same births in every run of a batch)
        dlist = sorted(round(r['delta0_pct'] / 100, 6) for r in res['scans']['sparc']['rows'] if r['delta0_pct'] > 0)
        parts = []
        for t in a['tags']:
            b0 = scan_npz('sparc', t, 0.0); lb0 = np.isfinite(b0['t']); dm = np.full(lb0.size, np.nan)
            for d in dlist[::-1]:
                b = scan_npz('sparc', t, d)
                if b is not None:
                    dm[np.isfinite(b['t']) & ~lb0] = d
            parts.append(dm)
        dmin = np.concatenate(parts)
        for k, ax in enumerate(axs):
            X = (a['R'], a['Z']) if k == 0 else (a['lam'], a['psiN'])
            ax.scatter(X[0][~la], X[1][~la], s=6, color='#d0d0d0', label='confined' if k == 0 else None)
            ax.scatter(X[0][lb], X[1][lb], s=14, color=GR, label='prompt loss (also without ripple)' if k == 0 else None)
            for d in dlist:
                sel = dmin == d
                if sel.any():
                    ax.scatter(X[0][sel], X[1][sel], s=40, color=SEQ.get(d, C2), edgecolor='black', lw=0.4, zorder=5,
                               label=f'ripple loss, first at {100*d:g}% ({sel.sum()})' if k == 0 else None)
        axs[0].set_aspect('equal'); axs[0].set_xlabel('R (m)'); axs[0].set_ylabel('Z (m)')
        axs[0].set_title(f'Birth points ({a["t"].size} alphas)', fontsize=12)
        axs[0].text(1.2, 1.32, 'GWB-stochastic tips:\nright of blue curves', fontsize=9, ha='left', color=C1)
        ax = axs[1]
        ax.set_xlabel('Birth pitch v_par / v'); ax.set_ylabel('Birth psiN')
        ax.set_title('Pitch and radius of lost alphas', fontsize=12)
        h1, l1 = axs[0].get_legend_handles_labels(); h2, l2 = ax.get_legend_handles_labels()
        fig.legend(h1 + h2, l1 + l2, loc='lower center', ncol=3, fontsize=10, markerscale=1.3)
        fig.suptitle(f'SPARC v32: where ripple-lost alphas are born (birth psiN 0.5-1 sampled)', fontsize=13)
        fig.tight_layout(rect=(0, 0.13, 1, 0.97)); fig.savefig(os.path.join(FIG, 'fig7_ripple_loss_births.png'), dpi=120); plt.close(fig)

    # ---------------- fig 8: example orbits
    p = os.path.join(OUT, 'orbit_examples.npz')
    if os.path.exists(p):
        o = np.load(p); f = load('sparc')
        fig, axs = plt.subplots(1, 2, figsize=(10, 5.6))
        ax = axs[0]
        ax.plot(f.Rb, f.Zb, color='#555555', lw=1.5)
        r0 = o['rt_0.0']; r1 = o['rt_0.01']
        ax.plot(r0[:, 1], r0[:, 3], color=GR, lw=3, label='no ripple: confined (thin banana)')
        ax.plot(r1[:, 1], r1[:, 3], color=C2, lw=2, label=f'1% ripple: lost at {r1[-1,0]*1e6:.1f} us')
        ax.plot(r1[0, 1], r1[0, 3], 'o', color='black', ms=7)
        ax.set_xlim(1.95, 2.45); ax.set_ylim(-0.45, 0.45)
        ax.set_aspect('equal'); ax.set_xlabel('R (m)'); ax.set_ylabel('Z (m)')
        ax.set_title('Alpha started in a ripple well\n(outboard midplane, v_par/v = 0.03)', fontsize=12)
        ax.legend(fontsize=9, loc='lower left')
        ax = axs[1]
        if 'sb_0.0' in o.files:
            for key, col, lab in (('sb_0.0', GR, 'no ripple'), ('sb_0.02', C1, '2% ripple')):
                r = o[key][:-1]
                ax.plot(r[:, 0] * 1e3, r[:, 5], '.', ms=3, color=col, label=lab)
            ax.axhline(1.0, color='#555555', lw=1)
            info = o['sb_index']
            ax.set_title(f'Stochastic banana: tip psiN over time\n(birth psiN {info[1]:.2f}, v_par/v {info[2]:.2f}; lost at {info[3]*1e3:.2f} ms)', fontsize=12)
            ax.set_xlabel('Time (ms)'); ax.set_ylabel('psiN at banana tips')
            ax.legend(fontsize=10, loc='lower right', markerscale=4)
        fig.tight_layout(); fig.savefig(os.path.join(FIG, 'fig8_ripple_orbits.png'), dpi=120); plt.close(fig)


if __name__ == '__main__':
    r = main()
    for m, s in r['scans'].items():
        for row in s['rows']:
            print(m, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()})
