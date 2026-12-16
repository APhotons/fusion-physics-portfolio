"""ripple.py : Module 10 extension, toroidal-field ripple from N = 18 discrete TF coils.

  python -u ripple.py val0 <machine> <t_max_us> <dt_ns>
        Original Module 10 birth ensemble (same 4320 alphas), 3D guiding-center kernel with
        delta0 = 0. Compares lost/confined verdicts with the stored axisymmetric run gc_<machine>.npz.
  python -u ripple.py scan <machine> <N> <psiN_lo> <psiN_hi> <t_max_ms> <dt_ns> <d1,d2,...> <seed> <tag>
        Births uniform in volume in psiN [lo, hi), isotropic pitch, random toroidal angle.
        The same births (same seed) are followed for every ripple amplitude, so differences are paired.

Ripple model (see fastfield.py): vacuum harmonic B_rip = grad[(F_edge delta0/N)(R/R_out)^N sin N phi].
delta(R) = delta0 (R/R_out)^N = delta0 exp(N ln(R/R_out)), roughly delta0 exp((R - R_out)/w), w = R_out/N.
delta0 is the ripple at the outboard midplane of the LCFS.
"""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from alphas import load, M, Q, V_ALPHA, birth_ensemble
import fastfield as ff
OUT = os.path.join(os.path.dirname(HERE), 'out'); os.makedirs(OUT, exist_ok=True)
NCOIL = 18


def sample(f, n, lo, hi, rng):
    R0, R1 = f.Rb.min(), f.Rb.max(); Z0, Z1 = f.Zlcfs_min, f.Zlcfs_max
    Rs, Zs = [], []
    while sum(len(r) for r in Rs) < n:
        R = rng.uniform(R0, R1, 20 * n); Z = rng.uniform(Z0, Z1, 20 * n)
        ok = rng.uniform(0, 1, R.size) < R / R1          # volume element 2 pi R dR dZ
        s = f.psiN(R, Z)
        ok &= (s >= lo) & (s < hi)
        Rs.append(R[ok]); Zs.append(Z[ok])
    R = np.concatenate(Rs)[:n]; Z = np.concatenate(Zs)[:n]
    return R, Z, f.psiN(R, Z)


def region_share(f, lo, hi, rng, n=4_000_000):
    """Share of all births (peaked (1-psiN)^2 and flat profiles) that fall in psiN [lo, hi)."""
    R0, R1 = f.Rb.min(), f.Rb.max(); Z0, Z1 = f.Zlcfs_min, f.Zlcfs_max
    R = rng.uniform(R0, R1, n); Z = rng.uniform(Z0, Z1, n)
    s = f.psiN(R, Z); ins = s < 1.0
    w = R * np.where(ins, (1 - np.clip(s, 0, 1)) ** 2, 0.0); wf = R * ins
    sel = ins & (s >= lo) & (s < hi)
    return float(w[sel].sum() / w.sum()), float(wf[sel].sum() / wf.sum())


def wstat(x, w):
    """weighted mean of x and its standard error (ratio estimator)."""
    w = w / w.sum(); p = float(np.sum(w * x))
    return p, float(np.sqrt(np.sum(w ** 2 * (x - p) ** 2)))


def run(f, d0, Y0, mu, t_max, dt):
    prm, sp, geo = ff.pack(f, d0, NCOIL)
    N = Y0.shape[0]
    t = np.empty(N); dE = np.empty(N); Ye = np.empty((N, 4))
    ff.gc_run(prm, sp, geo, np.ascontiguousarray(Y0), np.ascontiguousarray(mu), M, Q, dt,
              int(round(t_max / dt)), t, dE, Ye)
    return t, dE, Ye


def val0(mach, t_max, dt):
    import analyze as AN
    f = load(mach)
    ens = birth_ensemble(f)
    old = dict(np.load(os.path.join(OUT, f'gc_{mach}.npz')))
    assert np.allclose(old['R'], ens['R']) and np.allclose(old['lam'], ens['lam'])
    vpar = ens['lam'] * V_ALPHA
    mu = M * (V_ALPHA ** 2 - vpar ** 2) / (2 * f.Bmag(ens['R'], ens['Z']))
    Y0 = np.c_[ens['R'], np.zeros_like(vpar), ens['Z'], vpar]
    out = {}
    for lab, ph in (('phi0_zero', 0.0), ('phi0_random', None)):
        Y = Y0.copy()
        if ph is None:
            Y[:, 1] = np.random.default_rng(4).uniform(0, 2 * np.pi, Y.shape[0])
        t0 = time.time(); t, dE, Ye = run(f, 0.0, Y, mu, t_max, dt); wall = time.time() - t0
        lost_new = np.isfinite(t); lost_old = np.isfinite(old['t_lcfs'])
        g = dict(old); g['t_new'] = t
        rows = AN.surf_stats(g, 't_new', False)
        x = np.array([r['psiN'] for r in rows]); fl = np.array([r['f_lcfs'] for r in rows])
        tot = AN.weighted_total(f, x, fl, AN.source)[0]
        rows_o = AN.surf_stats(g, 't_lcfs', False)
        tot_o = AN.weighted_total(f, x, np.array([r['f_lcfs'] for r in rows_o]), AN.source)[0]
        both = lost_new & lost_old
        out[lab] = dict(N=int(t.size), n_lost_new=int(lost_new.sum()), n_lost_old=int(lost_old.sum()),
                        verdicts_differ=int(np.sum(lost_new != lost_old)),
                        loss_time_median_rel_diff=float(np.median(np.abs(t[both] / old['t_lcfs'][both] - 1))),
                        total_peaked_new=tot, total_peaked_old=tot_o, dE_max=float(dE.max()), wall_s=wall,
                        t_max_us=t_max * 1e6, dt_ns=dt * 1e9)
        print(lab, json.dumps(out[lab]), flush=True)
    json.dump(out, open(os.path.join(OUT, f'val0_{mach}.json'), 'w'), indent=1)


def scan(mach, N, lo, hi, t_max, dt, deltas, seed, tag):
    f = load(mach)
    rng = np.random.default_rng(seed)
    R, Z, s = sample(f, N, lo, hi, rng)
    lam = rng.uniform(-1, 1, N); phi0 = rng.uniform(0, 2 * np.pi, N)
    sh_p, sh_f = region_share(f, lo, hi, np.random.default_rng(5))
    vpar = lam * V_ALPHA
    mu = M * (V_ALPHA ** 2 - vpar ** 2) / (2 * f.Bmag(R, Z))
    Y0 = np.c_[R, phi0, Z, vpar]
    meta = dict(machine=mach, N=N, psiN_lo=lo, psiN_hi=hi, seed=seed, t_max_ms=t_max * 1e3, dt_ns=dt * 1e9,
                Ncoil=NCOIL, share_peaked=sh_p, share_flat=sh_f, runs={})
    jpath = os.path.join(OUT, f'scan_{mach}_{tag}.json')
    base = None
    for d0 in deltas:
        t0 = time.time(); t, dE, Ye = run(f, d0, Y0, mu, t_max, dt); wall = time.time() - t0
        lost = np.isfinite(t).astype(float)
        pp, sep = wstat(lost, (1 - s) ** 2); pf, sef = wstat(lost, np.ones_like(s))
        r = dict(delta0=d0, wall_s=wall, n_lost=int(lost.sum()), region_loss_peaked=pp, region_se_peaked=sep,
                 region_loss_flat=pf, region_se_flat=sef, total_peaked=pp * sh_p, total_peaked_se=sep * sh_p,
                 total_flat=pf * sh_f, total_flat_se=sef * sh_f, dE_max=float(dE.max()),
                 dE_median=float(np.median(dE)))
        if base is None and d0 == 0.0:
            base = lost
        if base is not None:
            dl = lost - base
            r['n_lost_extra_vs_0'] = int(dl.sum()); r['n_saved_vs_0'] = int(np.sum(dl < 0))
            w = (1 - s) ** 2; w = w / w.sum()
            r['extra_total_peaked'] = float(np.sum(w * dl)) * sh_p
            r['extra_total_peaked_se'] = float(np.sqrt(np.sum(w ** 2 * (dl - np.sum(w * dl)) ** 2))) * sh_p
            r['extra_total_flat'] = float(dl.mean()) * sh_f
            r['extra_total_flat_se'] = float(dl.std(ddof=1) / np.sqrt(N)) * sh_f
        meta['runs'][str(d0)] = r
        np.savez_compressed(os.path.join(OUT, f'scan_{mach}_{tag}_{d0}.npz'), R=R, Z=Z, psiN=s, lam=lam, phi0=phi0,
                            t=t, Yend=Ye.astype(np.float32), dE=dE.astype(np.float32))
        json.dump(meta, open(jpath, 'w'), indent=1)
        print(json.dumps(r), flush=True)


def recheck(mach, tag, d0, dt, nextra, seed):
    """Time-step check on the particles that matter for ripple: every ripple-induced loss at d0 plus
    `nextra` random trapped-pitch (|lambda| < 0.8) particles still confined at d0. Same births, new dt."""
    f = load(mach)
    a = np.load(os.path.join(OUT, f'scan_{mach}_{tag}_{d0}.npz')); b = np.load(os.path.join(OUT, f'scan_{mach}_{tag}_0.0.npz'))
    sc = json.load(open(os.path.join(OUT, f'scan_{mach}_{tag}.json')))
    la = np.isfinite(a['t']); lb = np.isfinite(b['t'])
    ex = np.where(la & ~lb)[0]
    pool = np.where(~la & (np.abs(a['lam']) < 0.8))[0]
    other = np.random.default_rng(seed).choice(pool, min(nextra, pool.size), replace=False)
    idx = np.r_[ex, other]
    vpar = a['lam'][idx] * V_ALPHA
    mu = M * (V_ALPHA ** 2 - vpar ** 2) / (2 * f.Bmag(a['R'][idx], a['Z'][idx]))
    Y0 = np.c_[a['R'][idx], a['phi0'][idx], a['Z'][idx], vpar]
    t0 = time.time(); t, dE, Ye = run(f, d0, Y0, mu, sc['t_max_ms'] * 1e-3, dt); wall = time.time() - t0
    lnew = np.isfinite(t); lold = la[idx]
    r = dict(machine=mach, delta0=d0, dt_old_ns=sc['dt_ns'], dt_new_ns=dt * 1e9, n_checked=int(idx.size),
             n_ripple_lost_checked=int(ex.size), n_confined_checked=int(other.size),
             verdicts_differ=int(np.sum(lnew != lold)), lost_old_confined_new=int(np.sum(lold & ~lnew)),
             confined_old_lost_new=int(np.sum(~lold & lnew)), dE_max_new=float(dE.max()), wall_s=wall)
    json.dump(r, open(os.path.join(OUT, f'recheck_{mach}_{tag}_{d0}.json'), 'w'), indent=1)
    print(json.dumps(r), flush=True)


if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'val0':
        val0(a[2], float(a[3]) * 1e-6, float(a[4]) * 1e-9)
    elif a[1] == 'scan':
        scan(a[2], int(a[3]), float(a[4]), float(a[5]), float(a[6]) * 1e-3, float(a[7]) * 1e-9,
             [float(x) for x in a[8].split(',')], int(a[9]), a[10])
    elif a[1] == 'recheck':
        recheck(a[2], a[3], float(a[4]), float(a[5]) * 1e-9, int(a[6]), int(a[7]))
