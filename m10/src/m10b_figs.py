"""m10b_figs.py : fig4 (full-orbit vs guiding-center prompt loss) and fig5 (ripple)."""
import os, json, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
B = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'out2')
C1, C2 = '#257de0', '#f47230'
SEQ = ['#b7d3f4', '#7fb0ea', '#257de0', '#0b3f80']   # one-hue ramp: delta0 = 0, 0.1, 0.3, 1 %
plt.rcParams.update({'font.size': 12, 'axes.edgecolor': '#c2c2c2', 'axes.grid': True, 'grid.color': '#e7e7e7',
                     'axes.spines.top': False, 'axes.spines.right': False, 'figure.facecolor': 'white'})
NAME = {'sparc': 'SPARC-target v32', 'iter': 'ITER-like'}


def wfrac(lost, w):
    w = w / w.sum(); p = np.sum(w * lost); return p, np.sqrt(np.sum(w ** 2 * (lost - p) ** 2))


def fig4():
    fig, axs = plt.subplots(2, 1, figsize=(7, 9))
    ax = axs[0]; x = np.arange(2); wd = 0.36
    for j, (key, col, lab) in enumerate((('gc', C2, 'Guiding center'), ('fo', C1, 'Full orbit (Boris)'))):
        v = []; e = []
        for m in ('sparc', 'iter'):
            r = json.load(open(f'{B}/prompt_{m}.json'))
            v.append(100 * r[f'total_peaked_{key}']); e.append(100 * r[f'total_peaked_{key}_se'])
        bars = ax.bar(x + (j - 0.5) * wd, v, wd * 0.94, yerr=e, color=col, label=lab, capsize=4,
                      error_kw=dict(ecolor='#555555', lw=1.2))
        for xi, vi in zip(x + (j - 0.5) * wd, v):
            ax.text(xi, vi + max(e) * 1.2 + 0.02, f'{vi:.2f}%', ha='center', va='bottom', fontsize=11)
    ax.set_xticks(x, [NAME['sparc'], NAME['iter']])
    ax.set_ylabel('Prompt loss, peaked births (%)')
    ax.set_title('Profile-weighted prompt loss of 3.5 MeV alphas\n(error bars: 1 standard error)', fontsize=12)
    ax.legend(frameon=False, loc='upper right'); ax.grid(axis='x', visible=False)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    ax = axs[1]
    edges = np.array([0.4, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0])
    for m, ls in (('sparc', '-'), ('iter', '--')):
        d = np.load(f'{B}/prompt_{m}.npz'); s = d['psiN']
        for key, col in (('t_gc', C2), ('t_fo', C1)):
            lost = np.isfinite(d[key]).astype(float); xs, ys = [], []
            for a, b in zip(edges[:-1], edges[1:]):
                sel = (s >= a) & (s < b)
                if sel.sum() >= 30:
                    xs.append(0.5 * (a + b)); ys.append(100 * lost[sel].mean())
            ax.plot(xs, ys, ls, color=col, lw=2, marker='o', ms=7)
    ax.plot([], [], '-', color='#555555', label=NAME['sparc']); ax.plot([], [], '--', color='#555555', label=NAME['iter'])
    ax.plot([], [], color=C1, lw=6, label='Full orbit'); ax.plot([], [], color=C2, lw=6, label='Guiding center')
    ax.legend(frameon=False, fontsize=10, loc='upper left')
    ax.set_xlabel('Birth surface psiN (guiding center)'); ax.set_ylabel('Lost in bin, all pitches (%)')
    ax.set_title('Same births, two orbit models', fontsize=12)
    fig.tight_layout(); fig.savefig(f'{B}/fig4_fullorbit_prompt.png', dpi=150, facecolor='white'); plt.close(fig)


def fig5():
    fig, axs = plt.subplots(3, 1, figsize=(7, 13))
    ax = axs[0]
    for m, col in (('sparc', C1), ('iter', C2)):
        r = json.load(open(f'{B}/ripple_{m}.json')); ks = sorted(r['runs'], key=float)
        d0 = np.array([float(k) for k in ks])
        b = np.load(f'{B}/ripple_{m}_{ks[0]}.npz'); l0 = np.isfinite(b['t']); w = (1 - b['psiN']) ** 2; w = w / w.sum()
        v, e = [], []
        for k in ks:
            x = np.isfinite(np.load(f'{B}/ripple_{m}_{k}.npz')['t']).astype(float) - l0
            p = np.sum(w * x); v.append(100 * p); e.append(100 * np.sqrt(np.sum(w ** 2 * (x - p) ** 2)))
        ax.errorbar(100 * d0, v, yerr=e, color=col, lw=2, marker='o', ms=8, capsize=4,
                    label=f"{NAME[m]} ({r['t_max_ms']:g} ms, {r['N']} alphas)")
    ax.set_xscale('symlog', linthresh=0.1); ax.set_xticks([0, 0.1, 0.3, 1], ['0', '0.1', '0.3', '1'])
    ax.set_xlabel('Peak ripple at outboard LCFS, delta0 (%)'); ax.set_ylabel('Extra loss from ripple (%)')
    ax.set_title('Extra alpha loss caused by ripple (same alphas, ripple on\nminus ripple off; peaked births; N = 18 coils; 1 s.e.)', fontsize=12)
    ax.legend(frameon=False, loc='upper left')
    for i, m in enumerate(('sparc', 'iter')):
        ax = axs[i + 1]; r = json.load(open(f'{B}/ripple_{m}.json')); ks = sorted(r['runs'], key=float)
        for k, col in zip(ks, SEQ):
            d = np.load(f'{B}/ripple_{m}_{k}.npz'); w = (1 - d['psiN']) ** 2; w = w / w.sum()
            t = d['t']; tt = np.r_[0, np.logspace(-4, np.log10(r['t_max_ms']), 400)]
            y = [100 * np.sum(w * (np.isfinite(t) & (t * 1e3 <= ti))) for ti in tt]
            ax.plot(tt, y, color=col, lw=2, label=f'delta0 = {100*float(k):g}%')
        ax.set_xscale('log'); ax.set_xlim(3e-4, r['t_max_ms'])
        ax.set_xlabel('Time after birth (ms)'); ax.set_ylabel('Cumulative loss (%)')
        ax.set_title(f'{NAME[m]}: cumulative loss, peaked births\n(0%, 0.1%, 0.3% curves coincide)', fontsize=12)
        ax.legend(frameon=False, fontsize=10, loc='lower right')
    fig.tight_layout(); fig.savefig(f'{B}/fig5_ripple_loss.png', dpi=150, facecolor='white'); plt.close(fig)


if __name__ == '__main__':
    import sys
    if 'fig4' in sys.argv: fig4()
    if 'fig5' in sys.argv: fig5()
