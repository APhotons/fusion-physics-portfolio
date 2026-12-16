"""alphas.py : prompt (first-orbit) loss of 3.5 MeV fusion alphas in two equilibria.

Library plus a command-line driver:
  python -u alphas.py gc  <machine> [t_max_us] [dt_ns]   guiding-center ensemble
  python -u alphas.py fo  <machine> [t_max_us]           Boris full-orbit sample
  python -u alphas.py q95 <machine>                      field-line q95 check
machine is 'sparc' (TokaMaker v32 export) or 'iter' (Module 2 ITER-like, delta +0.33).

Conventions follow field.py (Module 3 shaped field): B_R = -psi_Z/R, B_Z = psi_R/R,
B_phi = F/R, A_phi = psi/R, so P_phi = m v_par R b_phi + Q psi for a guiding center.
psiN = 0 on the axis and 1 on the LCFS.
"""
import sys, os, json, time
import numpy as np
from matplotlib.path import Path

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from field import ShapedField
from orbits import gc_rhs, fo_from_gc, _boris_rotate, M_ALPHA, E_CHARGE, speed_from_energy

OUT = os.path.join(os.path.dirname(HERE), 'out')
M, Q = M_ALPHA, 2.0 * E_CHARGE
E_ALPHA = 3.5e6 * E_CHARGE
V_ALPHA = speed_from_energy(E_ALPHA, M)          # nonrelativistic; v/c = 0.043
PSIN_BIRTH = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
NTHETA, NPITCH, NPITCH_MID = 16, 24, 48


def load(machine):
    f = ShapedField(os.path.join(OUT, 'eq_sparc_v32.npz' if machine == 'sparc' else 'eq_iterlike.npz'))
    d = f.d
    f.name = machine
    f.has_wall = 'wall_R' in d.files
    f.lcfs_path = Path(np.c_[f.Rb, f.Zb])
    f.Zlcfs_max, f.Zlcfs_min = float(f.Zb.max()), float(f.Zb.min())
    if f.has_wall:
        f.wall_path = Path(np.c_[d['wall_R'], d['wall_Z']])
    f.Rlo, f.Rhi = f.Rg[2], f.Rg[-3]
    f.Zlo, f.Zhi = f.Zg[2], f.Zg[-3]
    return f


def outside_lcfs(f, R, Z):
    """psiN >= 1, or beyond the LCFS's vertical extent (private-flux region below/above X-points)."""
    return (f.psiN(R, Z) >= 1.0) | (Z > f.Zlcfs_max) | (Z < f.Zlcfs_min)


def outside_wall(f, R, Z):
    out = (R < f.Rlo) | (R > f.Rhi) | (Z < f.Zlo) | (Z > f.Zhi)
    if f.has_wall and R.size:
        out |= ~f.wall_path.contains_points(np.c_[R, Z])
    return out


def surface_points(f, psiN, ntheta):
    """ntheta points on a flux surface (equal geometric angle about the axis) and their
    volume weights R dl / |grad psi| (so a sum over points approximates a volume average)."""
    nf = 64 * ntheta
    th, r, R, Z = f.trace_surface(psiN, nf)
    dR = np.gradient(R, th); dZ = np.gradient(Z, th)
    gp = np.hypot(f.sp.ev(R, Z, dx=1), f.sp.ev(R, Z, dy=1))
    w = R * np.hypot(dR, dZ) / gp
    idx = np.arange(0, nf, 64)
    wk = np.add.reduceat(w, idx)             # weight of each sector of 64 fine points
    return th[idx], R[idx], Z[idx], wk / wk.sum()


def volume_profile(f, n=60):
    """V(psiN) inside surfaces, from traced cross-sections (Pappus: V = 2 pi R_c A)."""
    x = np.linspace(0.02, 0.995, n); V = []
    for s in x:
        th, r, R, Z = f.trace_surface(s, 1024)
        A = 0.5 * np.abs(np.sum(R * np.roll(Z, -1) - np.roll(R, -1) * Z))
        Rc = np.sum((R + np.roll(R, -1)) * (R * np.roll(Z, -1) - np.roll(R, -1) * Z)) / (6 * A) * np.sign(
            np.sum(R * np.roll(Z, -1) - np.roll(R, -1) * Z))
        V.append(2 * np.pi * Rc * A)
    return np.r_[0.0, x], np.r_[0.0, V]


def birth_ensemble(f):
    """Guiding centers on each birth surface: NTHETA angles x NPITCH pitches (uniform in
    lambda = v_par/v, i.e. isotropic), plus NPITCH_MID pitches at the outboard midplane."""
    rows = []
    lam_s = -1 + (np.arange(NPITCH) + 0.5) * 2 / NPITCH
    lam_m = -1 + (np.arange(NPITCH_MID) + 0.5) * 2 / NPITCH_MID
    for k, s in enumerate(PSIN_BIRTH):
        th, R, Z, w = surface_points(f, s, NTHETA)
        for i in range(NTHETA):
            for lam in lam_s:
                rows.append((k, s, 0, i, th[i], R[i], Z[i], lam, w[i] / NPITCH))
        Rm = float(f.outboard_R(s)[0])
        for lam in lam_m:
            rows.append((k, s, 1, 0, 0.0, Rm, f.Z_axis, lam, 1.0 / NPITCH_MID))
    a = np.array(rows)
    keys = ['isurf', 'psiN', 'midset', 'itheta', 'theta', 'R', 'Z', 'lam', 'w']
    return {kk: a[:, j] for j, kk in enumerate(keys)}


# ------------------------------------------------------------------ guiding center
def run_gc(f, ens, t_max, dt, log_every=500):
    R = ens['R'].copy(); Z = ens['Z'].copy(); phi = np.zeros_like(R)
    B0 = f.Bmag(R, Z)
    vpar = ens['lam'] * V_ALPHA
    mu = M * (V_ALPHA ** 2 - vpar ** 2) / (2 * B0)
    N = R.size
    E0 = 0.5 * M * vpar ** 2 + mu * B0
    bP0 = f.gc_terms(R, Z)[2]
    P0 = M * vpar * R * bP0 + Q * f.psi(R, Z)
    t_lcfs = np.full(N, np.nan); t_wall = np.full(N, np.nan)
    flips = np.zeros(N, int); s0 = np.sign(vpar); dth = np.zeros(N)
    th_prev = np.arctan2(Z - f.Z_axis, R - f.R_axis)
    dE_max = np.zeros(N); dP_max = np.zeros(N)
    act = np.arange(N)                       # still being followed
    nsteps = int(round(t_max / dt)); h = dt
    for n in range(nsteps):
        r, z, vp, m_ = R[act], Z[act], vpar[act], mu[act]
        k1 = gc_rhs(f, r, z, vp, m_, M, Q)
        k2 = gc_rhs(f, r + .5 * h * k1[0], z + .5 * h * k1[2], vp + .5 * h * k1[3], m_, M, Q)
        k3 = gc_rhs(f, r + .5 * h * k2[0], z + .5 * h * k2[2], vp + .5 * h * k2[3], m_, M, Q)
        k4 = gc_rhs(f, r + h * k3[0], z + h * k3[2], vp + h * k3[3], m_, M, Q)
        w6 = h / 6
        r = r + w6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        phi[act] += w6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        z = z + w6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        vp = vp + w6 * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        R[act], Z[act] = r, z
        flips[act] += (np.sign(vp) != np.sign(vpar[act])).astype(int)
        vpar[act] = vp
        th = np.arctan2(z - f.Z_axis, r - f.R_axis)
        d = (th - th_prev[act] + np.pi) % (2 * np.pi) - np.pi
        dth[act] += d; th_prev[act] = th
        t = (n + 1) * dt
        if (n + 1) % 10 == 0 or n == nsteps - 1:
            B, bR, bP, bZ = f.gc_terms(r, z)[:4]
            E = 0.5 * M * vp ** 2 + m_ * B
            P = M * vp * r * bP + Q * f.psi(r, z)
            dE_max[act] = np.maximum(dE_max[act], np.abs(E / E0[act] - 1))
            dP_max[act] = np.maximum(dP_max[act], np.abs(P - P0[act]) / (Q * abs(f.psi_axis)))
        new_l = np.isnan(t_lcfs[act]) & outside_lcfs(f, r, z)
        t_lcfs[act[new_l]] = t
        crossed = ~np.isnan(t_lcfs[act])
        if f.has_wall:
            hit = np.zeros(act.size, bool)
            if crossed.any():
                hit[crossed] = outside_wall(f, r[crossed], z[crossed])
            t_wall[act[hit]] = t
            act = act[~hit]
        else:
            act = act[~crossed]
        if (n + 1) % log_every == 0:
            print(f'{f.name} step {n+1}/{nsteps} t={t*1e6:.1f} us active={act.size}', flush=True)
        if act.size == 0:
            break
    completed = (flips >= 2) | (np.abs(dth) >= 2 * np.pi)
    trapped = flips >= 1
    return dict(t_lcfs=t_lcfs, t_wall=t_wall, completed=completed, trapped_flag=trapped,
                flips=flips, dth=dth, dE_max=dE_max, dP_max=dP_max, mu=mu, B_birth=B0, P0=P0)


# ------------------------------------------------------------------ full orbit (Boris)
def run_fo(f, Rg, Zg, lam, phase, t_max, dt, check_every=5):
    """Boris orbits for particles whose first-order guiding center is (Rg, 0, Zg)."""
    Xgc = np.c_[Rg, np.zeros_like(Rg), Zg]
    vpar = lam * V_ALPHA; vperp = np.sqrt(V_ALPHA ** 2 - vpar ** 2)
    x0, v0 = fo_from_gc(f, Xgc, vpar, vperp, phase, M, Q)
    N = Rg.size
    x, y, z = x0[:, 0].copy(), x0[:, 1].copy(), x0[:, 2].copy()
    vx, vy, vz = v0[:, 0].copy(), v0[:, 1].copy(), v0[:, 2].copy()
    k = Q * dt / (2 * M)
    Bx, By, Bz = f.B_cart(x, y, z)
    vx, vy, vz = _boris_rotate(vx, vy, vz, Bx, By, Bz, -0.5 * k)
    t_lcfs = np.full(N, np.nan); t_wall = np.full(N, np.nan); dE_max = np.zeros(N)
    born_out = outside_lcfs(f, np.hypot(x, y), z)      # particle (not GC) already outside at t=0
    act = np.arange(N)
    nsteps = int(round(t_max / dt))
    for n in range(nsteps):
        Bx, By, Bz = f.B_cart(x[act], y[act], z[act])
        a, b, c = _boris_rotate(vx[act], vy[act], vz[act], Bx, By, Bz, k)
        vx[act], vy[act], vz[act] = a, b, c
        x[act] += dt * a; y[act] += dt * b; z[act] += dt * c
        if (n + 1) % check_every == 0:
            t = (n + 1) * dt
            Rn = np.hypot(x[act], y[act]); zn = z[act]
            new_l = np.isnan(t_lcfs[act]) & outside_lcfs(f, Rn, zn)
            t_lcfs[act[new_l]] = t
            crossed = ~np.isnan(t_lcfs[act])
            if f.has_wall:
                hit = np.zeros(act.size, bool)
                if crossed.any():
                    hit[crossed] = outside_wall(f, Rn[crossed], zn[crossed])
                t_wall[act[hit]] = t
                keep = ~hit
            else:
                keep = ~crossed
            v2 = vx[act] ** 2 + vy[act] ** 2 + vz[act] ** 2
            dE_max[act] = np.maximum(dE_max[act], np.abs(v2 / V_ALPHA ** 2 - 1))
            act = act[keep]
            if act.size == 0:
                break
        if (n + 1) % 50000 == 0:
            print(f'FO {f.name} step {n+1}/{nsteps} active={act.size}', flush=True)
    return dict(t_lcfs=t_lcfs, t_wall=t_wall, dE_max=dE_max, born_outside=born_out)


# ------------------------------------------------------------------ field-line q
def q_fieldline(f, psiN, nstep=4000):
    """Toroidal turns per poloidal turn of a field line started on the outboard midplane,
    integrated in the poloidal angle about the axis with RK4: dR/dth, dZ/dth, dphi/dth."""
    R0 = float(f.outboard_R(psiN)[0]); Z0 = f.Z_axis

    def rhs(s):
        R, Z = s[0], s[1]
        BR, BP, BZ = f.B_cyl(np.atleast_1d(R), np.atleast_1d(Z))
        x, y = R - f.R_axis, Z - f.Z_axis
        dth_dl = (x * BZ - y * BR) / (x * x + y * y)      # d(theta)/dt per unit field speed
        return np.array([BR[0], BZ[0], BP[0] / R]) / dth_dl[0]
    s = np.array([R0, Z0, 0.0]); h = 2 * np.pi / nstep
    for _ in range(nstep):
        k1 = rhs(s); k2 = rhs(s + .5 * h * k1); k3 = rhs(s + .5 * h * k2); k4 = rhs(s + h * k3)
        s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return abs(s[2]) / (2 * np.pi), float(np.hypot(s[0] - R0, s[1] - Z0))


def main():
    mode, machine = sys.argv[1], sys.argv[2]
    f = load(machine)
    if mode == 'q95':
        res = {}
        for s in (0.5, 0.9, 0.95):
            q, gap = q_fieldline(f, s)
            res[f'q_fieldline_psiN{s}'] = q; res[f'closure_m_psiN{s}'] = gap
        res['q95_reference'] = float(f.q95_m2)
        print(json.dumps(res)); json.dump(res, open(os.path.join(OUT, f'q95_{machine}.json'), 'w'), indent=1)
    elif mode == 'gc':
        t_max = float(sys.argv[3]) * 1e-6; dt = float(sys.argv[4]) * 1e-9
        tag = sys.argv[5] if len(sys.argv) > 5 else ''
        ens = birth_ensemble(f)
        if tag.startswith('sub'):          # dt-convergence subset: midplane set only
            sel = ens['midset'] == 1
            ens = {k: v[sel] for k, v in ens.items()}
        t0 = time.time()
        res = run_gc(f, ens, t_max, dt)
        res.update(ens); res['wall_s'] = time.time() - t0; res['t_max'] = t_max; res['dt'] = dt
        np.savez(os.path.join(OUT, f'gc_{machine}{tag}.npz'), **res)
        print('done', machine, tag, 'seconds', res['wall_s'], flush=True)
    elif mode == 'fo':
        t_max = float(sys.argv[3]) * 1e-6
        rng = np.random.default_rng(10)
        rows = []
        lam = -1 + (np.arange(24) + 0.5) * 2 / 24
        for s in (0.3, 0.6, 0.8):
            Rm = float(f.outboard_R(s)[0])
            for l in lam:
                for ph in rng.uniform(0, 2 * np.pi, 3):
                    rows.append((s, Rm, f.Z_axis, l, ph))
        a = np.array(rows)
        Bmax = f.Bmag(np.array([f.Rb.min()]), np.array([0.0]))[0]
        dt = 0.1 / (Q * Bmax / M)
        t0 = time.time()
        res = run_fo(f, a[:, 1], a[:, 2], a[:, 3], a[:, 4], t_max, dt)
        res.update(psiN=a[:, 0], R=a[:, 1], Z=a[:, 2], lam=a[:, 3], phase=a[:, 4],
                   dt=dt, t_max=t_max, wall_s=time.time() - t0)
        np.savez(os.path.join(OUT, f'fo_{machine}.npz'), **res)
        print('done FO', machine, 'dt', dt, 'seconds', res['wall_s'], flush=True)


if __name__ == '__main__':
    main()
