"""Fit the Krook-collision Vlasov scan and plot damping ratio vs nu_e, with PIC as horizontal lines."""
import glob, json, re, warnings
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from ia_pic2species import fit_damped_cos
from ia_dispersion import ia_root
warnings.filterwarnings('ignore')
plt.rcParams.update({"font.size": 10, "savefig.facecolor": "white"})
WIN = {10: (280, 1390), 20: (400, 1590)}
PIC = {10: 'data/tau10.npz', 20: 'data/tau20.npz'}
res = {}
for tau in (10, 20):
    g0 = ia_root(0.3, tau, 100).imag
    pts = []
    for fn in glob.glob(f'data_vlasov/vl_tau{tau}_a0.02*.npz'):
        m = re.search(r'nu=([0-9.e-]+)\.npz', fn)
        nu = float(m.group(1)) if m else 0.0
        d = np.load(fn); f = fit_damped_cos(d['t'], d['n_i'].real, *WIN[tau])
        pts.append((nu, f['gamma'] / g0))
    p = np.load(PIC[tau]); fp = fit_damped_cos(p['t'], p['n_i'].real, *WIN[tau])
    res[tau] = dict(vlasov=sorted(pts), pic_ratio=fp['gamma'] / g0)
fig, ax = plt.subplots(figsize=(7.2, 4.3))
cols = {10: '#2e86c1', 20: '#1b4f72'}
for tau, r in res.items():
    nus = [max(n, 1e-4 / 1.0) if n else 1e-4 for n, _ in r['vlasov']]
    ax.plot([n for n, _ in r['vlasov'] if n], [g for n, g in r['vlasov'] if n], 'o-', color=cols[tau], label=f'Vlasov + Krook, Te/Ti = {tau}')
    g_nc = [g for n, g in r['vlasov'] if n == 0]
    if g_nc:
        ax.plot([1e-4], g_nc, 's', color=cols[tau], mfc='white', ms=8)
    ax.axhline(r['pic_ratio'], color=cols[tau], ls='--', lw=1)
    ax.text(2.2e-4, r['pic_ratio'] + 0.02, f'PIC, Te/Ti = {tau}: {r["pic_ratio"]:.2f}', color=cols[tau], fontsize=8)
ax.axhline(1, color='k', lw=1); ax.text(1.1e-4, 1.02, 'linear Landau damping', fontsize=8)
ax.set_xscale('log'); ax.set_xlim(8e-5, 6e-3); ax.set_ylim(0, 1.1)
ax.set_xlabel('electron collision rate nu_e [omega_pe]  (open squares at left: no collisions)')
ax.set_ylabel('damping / linear kinetic damping')
ax.set_title('Ion-acoustic wave at alpha = 0.02: collisions restore damping\n(one rate, about 0.003 to 0.004 omega_pe, reproduces both PIC runs)', fontsize=9.5)
ax.grid(alpha=.3, which='both'); fig.tight_layout(); fig.savefig('ia_collision_scan.png', dpi=150)
json.dump({str(k): v for k, v in res.items()}, open('results_collision_scan.json', 'w'), indent=1, default=float)
print(json.dumps({str(k): v for k, v in res.items()}, indent=1, default=float))
