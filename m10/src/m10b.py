"""m10b.py : Module 10b drivers.
  python -u m10b.py prompt <machine> <N> <t_max_us>        full orbit + GC, same births, no ripple
  python -u m10b.py ripple <machine> <N> <t_max_ms> <dt_ns> <delta0,...>   GC with ripple
Births: guiding centers uniform in volume inside psiN in [cut, 1) (rejection sampling with
weight R), isotropic pitch, random gyrophase, random toroidal angle. The peaked profile
S ~ (1 - psiN)^2 enters as an importance weight; the share of all peaked-profile births that
lies inside the sampled region comes from a separate 4e6-point volume Monte Carlo.
"""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from alphas import load, M, Q, V_ALPHA, outside_lcfs
from orbits import fo_from_gc
import fastfield as ff
OUT = os.path.join(os.path.dirname(HERE), 'out2'); os.makedirs(OUT, exist_ok=True)
NCOIL = 18


def sample(f, n, cut, rng):
    R0, R1 = f.Rb.min(), f.Rb.max(); Z0, Z1 = f.Zlcfs_min, f.Zlcfs_max
    Rs, Zs = [], []
    while sum(len(r) for r in Rs) < n:
        R = rng.uniform(R0, R1, 4 * n); Z = rng.uniform(Z0, Z1, 4 * n)
        ok = rng.uniform(0, 1, R.size) < R / R1
        s = f.psiN(R, Z)
        ok &= (s >= cut) & (s < 1.0)
        Rs.append(R[ok]); Zs.append(Z[ok])
    R = np.concatenate(Rs)[:n]; Z = np.concatenate(Zs)[:n]
    return R, Z, f.psiN(R, Z)


def region_share(f, cut, rng, n=4_000_000):
    R0, R1 = f.Rb.min(), f.Rb.max(); Z0, Z1 = f.Zlcfs_min, f.Zlcfs_max
    R = rng.uniform(R0, R1, n); Z = rng.uniform(Z0, Z1, n)
    s = f.psiN(R, Z); ins = s < 1.0
    w = R * np.where(ins, (1 - np.clip(s, 0, 1)) ** 2, 0.0)
    wf = R * ins
    sel = ins & (s >= cut)
    return float(w[sel].sum() / w.sum()), float(wf[sel].sum() / wf.sum())


def stats(lost, w):
    """weighted loss fraction and its standard error (ratio estimator)."""
    w = w / w.sum(); p = float(np.sum(w * lost))
    se = float(np.sqrt(np.sum(w ** 2 * (lost - p) ** 2)))
    return p, se


def main():
    mode, mach = sys.argv[1], sys.argv[2]
    f = load(mach)
    rng = np.random.default_rng({'sparc': 101, 'iter': 202}[mach] + (0 if mode == 'prompt' else 7))
    cut = {'sparc': 0.4, 'iter': 0.6}[mach] if mode == 'prompt' else 0.0
    lammax, tag = 1.0, ''
    if mode == 'ripple' and len(sys.argv) > 7:      # targeted run: psiN >= cut, |lambda| < lammax
        cut, lammax, tag = float(sys.argv[7]), float(sys.argv[8]), sys.argv[9]
        rng = np.random.default_rng(999)
    N = int(sys.argv[3])
    R, Z, s = sample(f, N, cut, rng)
    lam = rng.uniform(-lammax, lammax, N); phase = rng.uniform(0, 2 * np.pi, N)
    phi0 = rng.uniform(0, 2 * np.pi / NCOIL, N)
    share_peaked, share_flat = region_share(f, cut, np.random.default_rng(5))
    vpar = lam * V_ALPHA
    mu = M * (V_ALPHA ** 2 - vpar ** 2) / (2 * f.Bmag(R, Z))
    meta = dict(machine=mach, N=N, cut=cut, lam_max=lammax, share_peaked=share_peaked, share_flat=share_flat)
    if mode == 'prompt':
        t_max = float(sys.argv[4]) * 1e-6
        prm, sp, geo = ff.pack(f, 0.0)
        Bmax = f.Bmag(np.array([f.Rb.min()]), np.array([0.0]))[0]
        dt = 0.1 / (Q * Bmax / M)
        x0, v0 = fo_from_gc(f, np.c_[R, np.zeros(N), Z], vpar, np.sqrt(V_ALPHA ** 2 - vpar ** 2), phase, M, Q)
        born_out = outside_lcfs(f, np.hypot(x0[:, 0], x0[:, 1]), x0[:, 2])
        tfo = np.empty(N); dEfo = np.empty(N)
        t0 = time.time()
        ff.fo_run(prm, sp, geo, np.ascontiguousarray(x0), np.ascontiguousarray(v0), Q / M, dt, int(t_max / dt), tfo, dEfo)
        wfo = time.time() - t0
        dtg = {'sparc': 4e-9, 'iter': 20e-9}[mach]
        Y0 = np.c_[R, np.zeros(N), Z, vpar]
        tgc = np.empty(N); dEgc = np.empty(N); t0 = time.time()
        ff.gc_run(prm, sp, geo, np.ascontiguousarray(Y0), mu, M, Q, dtg, int(t_max / dtg), tgc, dEgc)
        wgc = time.time() - t0
        w = (1 - s) ** 2
        lf, lg = np.isfinite(tfo).astype(float), np.isfinite(tgc).astype(float)
        pf, sef = stats(lf, w); pg, seg = stats(lg, w)
        res = dict(meta, t_max_us=t_max * 1e6, dt_fo_ns=dt * 1e9, dt_gc_ns=dtg * 1e9,
                   wall_fo_s=wfo, wall_gc_s=wgc, n_lost_fo=int(lf.sum()), n_lost_gc=int(lg.sum()),
                   n_born_outside_fo=int(born_out.sum()),
                   region_loss_fo=pf, region_se_fo=sef, region_loss_gc=pg, region_se_gc=seg,
                   total_peaked_fo=pf * share_peaked, total_peaked_fo_se=sef * share_peaked,
                   total_peaked_gc=pg * share_peaked, total_peaked_gc_se=seg * share_peaked,
                   total_flat_fo=lf.mean() * share_flat, total_flat_gc=lg.mean() * share_flat,
                   agreement=float(np.mean(lf == lg)), fo_only=int(np.sum((lf == 1) & (lg == 0))),
                   gc_only=int(np.sum((lf == 0) & (lg == 1))),
                   dE_fo_max=float(np.nanmax(dEfo)), dE_gc_max=float(np.nanmax(dEgc)))
        np.savez(os.path.join(OUT, f'prompt_{mach}.npz'), R=R, Z=Z, psiN=s, lam=lam, phase=phase,
                 t_fo=tfo, t_gc=tgc, born_out=born_out)
        json.dump(res, open(os.path.join(OUT, f'prompt_{mach}.json'), 'w'), indent=1)
        print(json.dumps(res, indent=1), flush=True)
    else:
        t_max = float(sys.argv[4]) * 1e-3; dtg = float(sys.argv[5]) * 1e-9
        deltas = [float(x) for x in sys.argv[6].split(',')]
        Y0 = np.ascontiguousarray(np.c_[R, phi0, Z, vpar])
        allres = {}
        for d0 in deltas:
            prm, sp, geo = ff.pack(f, d0, NCOIL)
            tgc = np.empty(N); dE = np.empty(N); t0 = time.time()
            ff.gc_run(prm, sp, geo, Y0, mu, M, Q, dtg, int(round(t_max / dtg)), tgc, dE)
            wall = time.time() - t0
            lost = np.isfinite(tgc).astype(float)
            pp, sep = stats(lost, (1 - s) ** 2)
            r = dict(delta0=d0, wall_s=wall, n_lost=int(lost.sum()), loss_peaked=pp, se_peaked=sep,
                     loss_flat=float(lost.mean()), se_flat=float(np.sqrt(lost.mean() * (1 - lost.mean()) / N)),
                     dE_max=float(dE.max()))
            allres[str(d0)] = r
            np.savez(os.path.join(OUT, f'ripple{tag}_{mach}_{d0}.npz'), R=R, Z=Z, psiN=s, lam=lam, phi0=phi0, t=tgc)
            print(json.dumps(r), flush=True)
        json.dump(dict(meta, t_max_ms=t_max * 1e3, dt_ns=dtg * 1e9, Ncoil=NCOIL, runs=allres),
                  open(os.path.join(OUT, f'ripple{tag}_{mach}.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
