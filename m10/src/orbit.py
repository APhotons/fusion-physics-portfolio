"""orbit.py : single guiding-center traces for the ripple study.

  python -u orbit.py bounce <machine>     bounce times of trapped alphas (delta0 = 0)
  python -u orbit.py example sparc        ripple-trapped and stochastic-banana examples (delta0 = 0 vs 1%)
"""
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from alphas import load, M, Q, V_ALPHA
import fastfield as ff
OUT = os.path.join(os.path.dirname(HERE), 'out')
NC = 18


def trace(f, d0, R, phi, Z, lam, t_max, dt, every):
    prm, sp, geo = ff.pack(f, d0, NC)
    vpar = lam * V_ALPHA
    mu = M * (V_ALPHA ** 2 - vpar ** 2) / (2 * f.Bmag(np.array([R]), np.array([Z]))[0])
    n = int(round(t_max / dt)); rec = np.zeros((n // every + 2, 6))
    k = ff.gc_trace(prm, sp, geo, np.array([R, phi, Z, vpar]), mu, M, Q, dt, n, every, rec)
    rec = rec[:k].copy()
    rec[:, 5] = 1 - rec[:, 5] / f.psi_axis          # psiN
    return rec


def bounce(mach):
    f = load(mach)
    dt = {'sparc': 4e-9, 'iter': 20e-9}[mach]
    out = {}
    for s in (0.3, 0.5, 0.7):
        R = float(f.outboard_R(s)[0])
        for lam in (0.1, 0.3, 0.5):
            rec = trace(f, 0.0, R, 0.0, f.Z_axis, lam, 200e-6, dt, 1)
            v = rec[:, 4]; idx = np.where(np.diff(np.sign(v)) != 0)[0]
            if idx.size >= 3:
                tb = float(np.mean(np.diff(rec[idx, 0])[::1]) * 2)   # two turning points per bounce
                out[f'psiN{s}_lam{lam}'] = tb
    vals = np.array(list(out.values()))
    out['median_us'] = float(np.median(vals) * 1e6); out['min_us'] = float(vals.min() * 1e6)
    out['max_us'] = float(vals.max() * 1e6)
    print(mach, json.dumps(out), flush=True)
    json.dump(out, open(os.path.join(OUT, f'bounce_{mach}.json'), 'w'), indent=1)


def example(mach):
    f = load(mach)
    dt = 4e-9
    res = {}
    # (a) ripple-trapped: outboard midplane, at a field minimum (cos N phi = -1), small v_par
    s0 = 0.85; R = float(f.outboard_R(s0)[0]); ph = np.pi / NC
    for d0 in (0.0, 0.01):
        rec = trace(f, d0, R, ph, f.Z_axis, 0.03, 100e-6, dt, 5)
        res[f'rt_{d0}'] = rec
    # (b) stochastic banana: chosen from the scan (lost at 2%, confined at 0, long loss time)
    a = np.load(os.path.join(OUT, 'scan_sparc_main_0.02.npz')); b = np.load(os.path.join(OUT, 'scan_sparc_main_0.0.npz'))
    cand = np.where(np.isfinite(a['t']) & ~np.isfinite(b['t']))[0]
    if cand.size:
        i = cand[np.argmax(a['t'][cand])]        # longest-lived ripple loss: a slow banana random walk
        for d0 in (0.0, 0.02):
            rec = trace(f, d0, a['R'][i], a['phi0'][i], a['Z'][i], a['lam'][i], 1.2e-3, 8e-9, 1)
            v = rec[:, 4]; idx = np.where(np.diff(np.sign(v)) != 0)[0]
            res[f'sb_{d0}'] = np.r_[rec[idx], rec[-1:]]          # banana tips only (keeps the file small)
        res['sb_index'] = np.array([i, a['psiN'][i], a['lam'][i], a['t'][i]])
    np.savez_compressed(os.path.join(OUT, 'orbit_examples.npz'), **res)
    print({k: v.shape for k, v in res.items()}, flush=True)


if __name__ == '__main__':
    {'bounce': bounce, 'example': example}[sys.argv[1]](sys.argv[2])
