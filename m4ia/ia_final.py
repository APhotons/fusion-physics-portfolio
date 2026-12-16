from pathlib import Path as _PortfolioPath
import sys, json, os, warnings
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[1] / 'm4ia'))
warnings.filterwarnings('ignore')
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import ia_analyze as a
from ia_linvlasov import run_linear
from ia_pic2species import fit_damped_cos
os.chdir(str(_PortfolioPath(__file__).resolve().parents[1] / 'm4ia'))
a.WINDOWS.update({"tau20_a002h":(400,1590),"tau10_a002h":(280,1390),"tau20_a005":(400,1590),"tau20_a01":(400,1590),"tau3":(150,350),"tau3_a01":(150,350)})
rows = a.analyze()
k = 0.3
for n, r in rows.items():
    d = np.load(f'data/{n}.npz'); t = d['t']; E = np.abs(d['E1'])
    t0, t1 = r['fit_window']
    m = (t >= t0) & (t <= t0 + 200)
    Eamp = float(E[m].max())
    phi = abs(r['amplitude_at_t0'])  # Boltzmann electrons: e phi/Te ~ delta n at window start
    wbe = k*np.sqrt(phi)            # electron bounce freq (me=1, e=1, omega_pe units)
    wbi = k*np.sqrt(phi/r['M'])
    r.update(E1_amp_window_start=Eamp, phi_amp=phi, omega_bounce_e=wbe, omega_bounce_i=wbi,
             oneil_e=wbe/abs(r['gamma_kinetic']), oneil_i=wbi/abs(r['gamma_kinetic']))
# linear Vlasov check on same windows
lin = {}
for tau, M, T, t0, t1 in [(20,100,1600,400,1590),(10,100,1400,280,1390),(3,100,800,150,350)]:
    d = run_linear(k, tau, M, T)
    f = fit_damped_cos(d['t'], d['n_i'].real, t0, t1)
    lin[f'tau{tau}'] = dict(omega=f['omega'], gamma=f['gamma'], window=[t0,t1])
    lin[f'tau{tau}']['t'] = d['t']; lin[f'tau{tau}']['ni'] = d['n_i'].real
out = dict(runs={k_: a.clean(v) for k_, v in rows.items()},
           linear_vlasov_same_window={k_: dict(omega=v['omega'], gamma=v['gamma'], window=v['window']) for k_, v in lin.items()})
json.dump(a.clean(out), open('results_ion_acoustic_v2.json','w'), indent=1)

plt.rcParams.update({"font.size": 10, "savefig.facecolor": "white"})
# Fig 1: tau20 alpha 0.02 PIC vs linear Vlasov, normalized
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
for ax, (n, key) in zip(axs, [('tau10','tau10'), ('tau20','tau20')]):
    d = np.load(f'data/{n}.npz'); r = rows[n]
    ax.plot(d['t'], d['n_i'].real/r['alpha'], color='#2e86c1', lw=1, label=f"PIC, alpha = {r['alpha']}")
    L = lin[key]; ax.plot(L['t'], L['ni']/1.0, color='k', lw=1, ls='--', label='linearized Vlasov (no particles)')
    ax.axvspan(*r['fit_window'], color='0.93', zorder=0)
    ax.set_title(f"Te/Ti = {r['tau']:g}: PIC gamma {r['gamma_pic']:.5f}, linear {L['gamma']:.5f}", fontsize=10)
    ax.set_xlabel('t [1/omega_pe]'); ax.set_ylabel('ion density mode / alpha'); ax.axhline(0, color='0.7', lw=.6)
axs[0].legend(fontsize=8, loc='upper right')
fig.suptitle('Ion-acoustic wave (k lambda_De = 0.3, mi/me = 100): PIC damps more slowly than linear theory (shaded = fit window)', fontsize=10.5)
fig.tight_layout(); fig.savefig('ia_pic_vs_linear.png', dpi=150); plt.close(fig)
# Fig 2: measured gamma / kinetic gamma vs O'Neil parameter
fig, ax = plt.subplots(figsize=(7.5, 4.4))
for n, r in rows.items():
    if n == 'tau1': continue
    noisy = n.endswith('h')
    ax.plot(r['oneil_e'], r['gamma_pic']/r['gamma_kinetic'], 'o' if not noisy else 'x', ms=8,
            color={'3':'#e67e22','10':'#2e86c1','20':'#1b4f72'}[str(int(r['tau']))], mfc='white' if noisy else None)
    ax.annotate(f"Te/Ti {r['tau']:g}, alpha {r['alpha']:g}", (r['oneil_e'], r['gamma_pic']/r['gamma_kinetic']),
                textcoords='offset points', xytext=(6, 4), fontsize=7.5)
ax.axhline(1, color='k', lw=1); ax.text(0.95, 1.03, 'linear Landau damping (kinetic root)', fontsize=8); ax.set_xlim(0.9, 45); ax.set_ylim(-0.7, 1.15)
ax.axhline(0, color='0.6', lw=.6)
ax.set_xscale('log'); ax.set_xlabel("electron bounce rate / linear damping rate (omega_be / |gamma|)")
ax.set_ylabel('measured gamma / kinetic gamma')
ax.set_title('Ion-acoustic damping in PIC vs trapping strength\n(circles: alpha 0.005 to 0.03; crosses: alpha 0.002, noise-dominated)', fontsize=9.5)
ax.grid(alpha=.3, which='both'); fig.tight_layout(); fig.savefig('ia_damping_vs_trapping.png', dpi=150); plt.close(fig)
for n, r in rows.items():
    print(n, 'alpha', r['alpha'], 'g ratio %.2f' % (r['gamma_pic']/r['gamma_kinetic']), 'w err %.2f%%' % r['omega_err_pct'], 'E1 %.1e' % r['E1_amp_window_start'], "oneil_e %.1f oneil_i %.2f" % (r['oneil_e'], r['oneil_i']), 'dE %.1e' % r['energy_rel_drift'])
print({k_: (v['omega'], v['gamma']) for k_, v in lin.items()})
