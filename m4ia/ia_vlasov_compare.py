"""Compare PIC, nonlinear Vlasov (small and PIC amplitude) and linear theory; write JSON and figure."""
import json, warnings
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from ia_pic2species import fit_damped_cos
from ia_dispersion import ia_root
warnings.filterwarnings('ignore')
plt.rcParams.update({"font.size": 10, "savefig.facecolor": "white"})
cases = [(10, (280, 1390), 'tau10'), (20, (400, 1590), 'tau20')]
out = {}
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
for ax, (tau, win, pic) in zip(axs, cases):
    w = ia_root(0.3, tau, 100)
    row = dict(kinetic_omega=w.real, kinetic_gamma=w.imag, window=list(win))
    p = np.load(f'data/{pic}.npz')
    fp = fit_damped_cos(p['t'], p['n_i'].real, *win)
    row['pic_alpha0.02'] = dict(omega=fp['omega'], gamma=fp['gamma'], gamma_ratio=fp['gamma'] / w.imag)
    ax.plot(p['t'], p['n_i'].real / 0.02, color='#2e86c1', lw=1.1, label='PIC, alpha = 0.02')
    for a, col, ls in ((0.02, '#c0392b', '-'), (1e-5, 'k', '--')):
        d = np.load(f'data_vlasov/vl_tau{tau}_a{a:g}.npz')
        f = fit_damped_cos(d['t'], d['n_i'].real, *win)
        row[f'vlasov_nonlinear_alpha{a:g}'] = dict(omega=f['omega'], gamma=f['gamma'], gamma_ratio=f['gamma'] / w.imag,
                                                   runtime_s=float(d['runtime_s']))
        ax.plot(d['t'], d['n_i'].real / a, color=col, ls=ls, lw=1.1,
                label=f'Vlasov (no particles), alpha = {a:g}')
    ax.axvspan(*win, color='0.93', zorder=0); ax.axhline(0, color='0.7', lw=.6)
    ax.set_title(f"Te/Ti = {tau}: damping / linear = PIC {row['pic_alpha0.02']['gamma_ratio']:.2f}, "
                 f"Vlasov(0.02) {row['vlasov_nonlinear_alpha0.02']['gamma_ratio']:.2f}, "
                 f"Vlasov(1e-5) {row['vlasov_nonlinear_alpha1e-05']['gamma_ratio']:.2f}", fontsize=9)
    ax.set_xlabel('t [1/omega_pe]'); ax.set_ylabel('ion density mode / alpha')
    out[f'tau{tau}'] = row
axs[0].legend(fontsize=8, loc='upper right')
fig.suptitle('Ion-acoustic wave: a noise-free nonlinear Vlasov code damps at the linear rate for a tiny seed and stalls at the PIC amplitude', fontsize=10)
fig.tight_layout(); fig.savefig('ia_vlasov_check.png', dpi=150); plt.close(fig)
json.dump(out, open('results_vlasov_check.json', 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
