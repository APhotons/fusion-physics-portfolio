"""Plot the TokaMaker shaping scan (runs/scan/shaping_scan_scan.json) -> shaping_scan.png"""
import json, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = json.load(open(sys.argv[1])); rows = [r for r in d['rows'] if 'error' not in r and np.isfinite(r.get('kappa', np.nan))]
dts = sorted(set(r['delta_target'] for r in rows)); cols = ['#257de0', '#00b894', '#f47230', '#6a4ce2']
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': '#e7e7e7'})
fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))
for dt, c in zip(dts, cols):
    rr = sorted([r for r in rows if r['delta_target'] == dt], key=lambda r: r['kappa'])
    k = [r['kappa'] for r in rr]
    mk = ['o' if r['diverted'] else 's' for r in rr]
    ax[0].plot([r['kappa_target'] for r in rr], [r['delta'] for r in rr], '-', color=c, label=f'target delta {dt:g}')
    ax[1].plot(k, [r['q95'] for r in rr], '-', color=c, label=f'target delta {dt:g}')
    ax[2].plot(k, [r['fcp'] for r in rr], '-', color=c, label=f'target delta {dt:g}')
    for r, m in zip(rr, mk):
        ax[0].plot(r['kappa_target'], r['delta'], m, color=c, mfc=c if m == 'o' else 'white')
        ax[1].plot(r['kappa'], r['q95'], m, color=c, mfc=c if m == 'o' else 'white')
        ax[2].plot(r['kappa'], r['fcp'], m, color=c, mfc=c if m == 'o' else 'white')
    ax[0].axhline(dt, color=c, lw=0.8, ls=':')
ax[0].set_xlabel('target elongation'); ax[0].set_ylabel('achieved triangularity'); ax[0].set_title('(a) achieved vs target triangularity\n(dotted: target; filled: diverted, open: limited)', loc='left', fontsize=10)
ax[1].set_xlabel('achieved elongation'); ax[1].set_ylabel('q95 at Ip = 15 MA'); ax[1].set_title('(b) q95 at fixed 15 MA current', loc='left', fontsize=10)
ax[2].axhline(2, color='#ec4647', lw=1); ax[2].text(1.56, 1.93, 'project limit: gamma*tauW < 2', color='#ec4647', fontsize=8, va='top')
ax[2].set_xlabel('achieved elongation'); ax[2].set_ylabel('gamma * tau_W'); ax[2].set_title('(c) vertical stability gets harder with elongation', loc='left', fontsize=10)
ax[1].legend(fontsize=8, frameon=False)
fig.suptitle('TokaMaker shaping scan on one fixed ITER-size machine (8 PF coils, D-shaped vessel)', fontweight='bold')
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150, facecolor='white')
