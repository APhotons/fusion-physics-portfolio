"""Re-check the two Module 4 outliers: warm-scan vt=0 row and cold k v0=0.2 point.
Runs the same setups and fits log|E_k| over several fixed windows."""
from pathlib import Path as _PortfolioPath
import sys, json, time, numpy as np
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[1] / 'm4'))
import run_all as R
from pic1d import PIC1D
out = {}
def windows(t, a, wins):
    res = []
    for lo, hi in wins:
        m = (t >= lo) & (t <= hi)
        p = np.polyfit(t[m], np.log(a[m]), 1)
        res.append(dict(window=[lo, hi], gamma=float(p[0]), log10_amp_range=[float(np.log10(a[m].min())), float(np.log10(a[m].max()))]))
    return res
# 1) warm-scan vt = 0 row (same settings as study_warm)
k = R.K_MAX_COLD; L = 2*np.pi/k
x, v = R.load_two_stream(2**19, L, 1.0, 0.0, quiet=True, seed_modes=[(1, 1e-5, 0.0)])
sim = PIC1D(L, 64, x, v, 0.1); tic = time.time(); d = sim.run(85.0, modes=(1,)); a = np.abs(d['Ek'][:, 0]); t = d['t']
out['warm_vt0'] = dict(gamma_theory=0.3535533905932738, runtime_s=time.time()-tic,
    t_sample=t[::20].tolist(), log10_a_sample=np.log10(a[::20]).tolist(),
    fits=windows(t, a, [(5, 15), (10, 20), (15, 25), (17, 30), (20, 35), (17, 44.2)]))
print(json.dumps(out['warm_vt0']['fits'], indent=0), flush=True)
json.dump(out, open(str(_PortfolioPath(__file__).resolve().parents[1] / 'm4fix/refit_results.json'), 'w'), indent=1)
# 2) cold k v0 = 0.2 (validation gamma_vs_k setup: quiet, seed 1e-6)
import inspect
print(inspect.signature(R.load_two_stream))
