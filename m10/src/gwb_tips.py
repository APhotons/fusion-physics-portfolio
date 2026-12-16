"""gwb_tips.py : banana-tip test of the GWB criterion against the ripple scan.

For every alpha in a scan batch that is still confined at delta0 = 0, follow it for 60 us
(SPARC) / 150 us (ITER) without ripple and record where v_par changes sign (banana tips).
A trapped alpha is called 'GWB-stochastic' at ripple delta0 if, at its tips,
    delta(R_tip) = delta0 (R_tip / R_out)^N  >  delta_GWB(psiN_tip)
with delta_GWB from gwb2.py (outboard-midplane flux-function form). Then compare with which
alphas were actually lost at that delta0.
  python -u gwb_tips.py <machine> <tag>
"""
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from alphas import load
from orbit import trace
OUT = os.path.join(os.path.dirname(HERE), 'out')
NC = 18


def main(mach, tag):
    f = load(mach); chk = json.load(open(os.path.join(OUT, 'ripple_checks.json')))[mach]
    g = chk['gwb']; s_g = np.array(g['psiN']); dG = np.array(g['delta_GWB']); R_out = chk['R_out_m']
    b = np.load(os.path.join(OUT, f'scan_{mach}_{tag}_0.0.npz'))
    conf = np.where(~np.isfinite(b['t']))[0]
    tmax, dt = {'sparc': (60e-6, 8e-9), 'iter': (150e-6, 20e-9)}[mach]
    tipR = np.full(b['t'].size, np.nan); tipS = np.full(b['t'].size, np.nan); tipZ = np.full(b['t'].size, np.nan)
    for i in conf:
        rec = trace(f, 0.0, b['R'][i], b['phi0'][i], b['Z'][i], b['lam'][i], tmax, dt, 1)
        v = rec[:, 4]; idx = np.where(np.diff(np.sign(v)) != 0)[0]
        if idx.size >= 2:
            j = idx[np.argmax(rec[idx, 1])]           # outermost-R tip (where ripple is largest)
            tipR[i], tipZ[i], tipS[i] = rec[j, 1], rec[j, 3], rec[j, 5]
    trapped = np.isfinite(tipR)
    out = dict(machine=mach, tag=tag, n_confined_at_0=int(conf.size), n_trapped=int(trapped.sum()), by_delta={})
    for fn in sorted(os.listdir(OUT)):
        pre = f'scan_{mach}_{tag}_'
        if not (fn.startswith(pre) and fn.endswith('.npz')):
            continue
        d0 = float(fn[len(pre):-4])
        if d0 == 0:
            continue
        a = np.load(os.path.join(OUT, fn)); lost = np.isfinite(a['t'])
        ratio = np.full(tipR.size, np.nan)
        ratio[trapped] = d0 * (tipR[trapped] / R_out) ** NC / np.interp(tipS[trapped], s_g, dG)
        stoch = trapped & (ratio > 1)
        ripple_lost = lost & ~np.isfinite(b['t'])
        out['by_delta'][str(d0)] = dict(
            n_trapped_gwb_stochastic=int(stoch.sum()), n_trapped_not_stochastic=int((trapped & ~stoch).sum()),
            lost_among_stochastic=int((ripple_lost & stoch).sum()),
            lost_among_trapped_not_stochastic=int((ripple_lost & trapped & ~stoch).sum()),
            lost_among_passing=int((ripple_lost & ~trapped).sum()),
            n_ripple_lost=int(ripple_lost.sum()))
        print(mach, tag, d0, out['by_delta'][str(d0)], flush=True)
    np.savez_compressed(os.path.join(OUT, f'tips_{mach}_{tag}.npz'), tipR=tipR, tipZ=tipZ, tipS=tipS)
    json.dump(out, open(os.path.join(OUT, f'gwb_tips_{mach}_{tag}.json'), 'w'), indent=1)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
