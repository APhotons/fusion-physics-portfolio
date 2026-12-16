from pathlib import Path as _PortfolioPath
import sys, json, numpy as np
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[1] / 'm4'))
import run_all as R
from pic1d import PIC1D
kk = 0.2; Lk = 2*np.pi/kk; gth = float(R.cold_two_stream_gamma(kk))
x, v = R.load_two_stream(2**17, Lk, 1.0, 0.0, quiet=True, seed_modes=[(1, 1e-6, 0.0)])
sim = PIC1D(Lk, 64, x, v, 0.05, shape_correction=2)
d = sim.run(14.0/gth + 12.0, modes=(1, 2, 3))
t = d['t']; A = np.abs(d['Ek'])
fits = []
for lo, hi in [(5, 20), (10, 25), (15, 30), (20, 35), (25, 40), (39.65, 77.2)]:
    m = (t >= lo) & (t <= hi); p = np.polyfit(t[m], np.log(A[m, 0]), 1)
    fits.append(dict(window=[lo, hi], gamma=float(p[0]), err_pct=100*(p[0]/gth-1)))
g2 = [float(R.cold_two_stream_gamma(n*kk)) for n in (2, 3)]
res = dict(k=kk, gamma_theory=gth, harmonic_gamma_theory={'2k': g2[0], '3k': g2[1]}, fits=fits,
           t_sample=t[::40].tolist(), log10_E1=np.log10(A[::40, 0]).tolist(), log10_E2=np.log10(A[::40, 1]+1e-300).tolist(), log10_E3=np.log10(A[::40, 2]+1e-300).tolist())
json.dump(res, open('refit_k02.json', 'w'), indent=1)
print(gth, g2)
for f in fits: print(f['window'], round(f['gamma'], 4), round(f['err_pct'], 2))
for i in range(0, len(t), 400): print(round(t[i], 1), ['%.2f' % np.log10(A[i, j] + 1e-300) for j in range(3)])
