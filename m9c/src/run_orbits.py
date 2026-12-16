"""run_orbits.py : deuteron orbits in the Module 2 shaped equilibria.

Usage:
  python run_orbits.py trapped <pos|neg> <E_keV> [n_per_sign] [nsteps]
  python run_orbits.py banana  <pos|neg>
  python run_orbits.py fullorbit <pos|neg>

Pushers are Module 3's (orbits.py): gc_push (RK4 drift-kinetic guiding center)
and boris_push (full orbit). The field is field.ShapedField.
P_phi in this convention is m R v_phi + Q psi (Module 2: psi = R A_phi).
"""
import sys, os, json, time
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from field import ShapedField
from orbits import gc_push, boris_push, guiding_center_from_fo, fo_from_gc, M_DEUTERON, E_CHARGE, KEV
from bootstrap import trapped_fraction

OUT = os.path.join(os.path.dirname(HERE), "out")
m, Q = M_DEUTERON, E_CHARGE


def surface_info(f, x, ntheta=2048):
    """Bmin, Bmax on surface x, B at the outboard midplane launch point, eps,
    and the Module 8 flux-surface-averaged trapped fraction (exact formula)."""
    th, r, R, Z = f.trace_surface(x, ntheta)
    B = f.Bmag(R, Z)
    BR, Bp, BZ = f.B_cyl(R, Z)
    Bpol = np.hypot(BR, BZ)
    # dl / B_pol per dtheta along a ray parametrisation: dl = sqrt(r^2 + r'^2) dtheta
    k = np.fft.fftfreq(ntheta, d=1.0 / ntheta)
    dr = np.real(np.fft.ifft(1j * k * np.fft.fft(r)))
    w = np.sqrt(r ** 2 + dr ** 2) / Bpol
    Rl = float(f.outboard_R(x)[0])
    Bl = float(f.Bmag(np.array([Rl]), np.array([f.Z_axis]))[0])
    eps = (R.max() - R.min()) / (R.max() + R.min())
    return dict(psiN=float(x), R_launch=Rl, B_launch=Bl, Bmin=float(B.min()), Bmax=float(B.max()),
                eps=float(eps), Bpol_launch=float(np.hypot(*np.array(f.B_cyl(np.array([Rl]), np.array([f.Z_axis])))[[0, 2], 0])),
                ft_fluxsurface_m8=float(trapped_fraction(B[None, :], w[None, :])[0]),
                ft_local_pred=float(np.sqrt(1.0 - Bl / B.max())),
                ft_simple_eps=float(np.sqrt(2 * eps / (1 + eps))))


def gc_invariants(f, R, Z, vpar, mu):
    B, bR, bP, bZ = f.gc_terms(R, Z)[:4]
    E = 0.5 * m * vpar ** 2 + mu * B
    Pphi = m * vpar * R * bP + Q * f.psi(R, Z)
    return E, Pphi


# ----------------------------------------------------------------------------- trapped fraction
def run_trapped(tag, E_keV, n_per_sign=150, nsteps=6000, step_m=0.2):
    f = ShapedField(os.path.join(OUT, f"eq_{tag}.npz"))
    xs = [0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85]
    infos = [surface_info(f, x) for x in xs]
    E = E_keV * KEV
    v = np.sqrt(2 * E / m)
    lam1 = (np.arange(n_per_sign) + 0.5) / n_per_sign       # |v_par / v| bins, uniform in (0, 1)
    lam = np.concatenate([lam1, -lam1])
    R = np.concatenate([np.full(lam.size, s["R_launch"]) for s in infos])
    L = np.tile(lam, len(xs))
    Z = np.full(R.size, f.Z_axis)
    B = f.Bmag(R, Z)
    vpar = L * v
    mu = m * (v * v - vpar ** 2) / (2 * B)
    s0 = np.sign(vpar)
    st = dict(th=np.zeros(R.size), dth=np.zeros(R.size), flipped=np.zeros(R.size, bool),
              psiN_min=f.psiN(R, Z), psiN_max=f.psiN(R, Z), E0=gc_invariants(f, R, Z, vpar, mu))
    E0, P0 = st["E0"]
    st["dE"] = np.zeros(R.size); st["dP"] = np.zeros(R.size)
    dt = step_m / v

    def on_save(t, Rn, phin, Zn, vn):
        th = np.arctan2(Zn - f.Z_axis, Rn - f.R_axis)
        d = (th - st["th"] + np.pi) % (2 * np.pi) - np.pi
        st["dth"] += d; st["th"] = th
        st["flipped"] |= np.sign(vn) != s0
        pn = f.psiN(Rn, Zn)
        st["psiN_min"] = np.minimum(st["psiN_min"], pn); st["psiN_max"] = np.maximum(st["psiN_max"], pn)
        if int(round(t / dt)) % 50 == 0:
            En, Pn = gc_invariants(f, Rn, Zn, vn, mu)
            st["dE"] = np.maximum(st["dE"], np.abs(En / E0 - 1))
            st["dP"] = np.maximum(st["dP"], np.abs(Pn - P0) / (Q * abs(f.psi_axis)))

    t0 = time.time()
    gc_push(f, R, np.zeros_like(R), Z, vpar, mu, m, Q, dt, nsteps, save_every=1, on_save=on_save)
    cls = np.full(R.size, -1)
    cls[st["flipped"]] = 1
    cls[(np.abs(st["dth"]) >= 2 * np.pi) & ~st["flipped"]] = 0
    n2 = lam.size
    rows = []
    for i, s in enumerate(infos):
        c = cls[i * n2:(i + 1) * n2]
        ltr = L[i * n2:(i + 1) * n2][c == 1]
        # boundary pitch on each side: largest |lambda| still trapped (bin-midpoint resolution)
        lc_co = float(ltr[ltr > 0].max()) if np.any(ltr > 0) else 0.0
        lc_ctr = float(-ltr[ltr < 0].min()) if np.any(ltr < 0) else 0.0
        sl = slice(i * n2, (i + 1) * n2)
        rows.append(dict(s, ft_orbit=float(np.mean(c == 1)), n_undecided=int(np.sum(c == -1)),
                         lam_c_co=lc_co, lam_c_ctr=lc_ctr,
                         max_rel_dE=float(st["dE"][sl].max()),
                         max_dPphi_over_Qpsiax=float(st["dP"][sl].max()),
                         psiN_excursion_max=float(np.max(st["psiN_max"][sl] - st["psiN_min"][sl]))))
        print(json.dumps(rows[-1]), flush=True)
    res = dict(tag=tag, delta=f.delta, E_keV=E_keV, n_pitch=int(n2), dt_s=dt, nsteps=nsteps,
               t_max_s=dt * nsteps, pitch_bin=1.0 / n_per_sign, runtime_s=time.time() - t0, surfaces=rows)
    json.dump(res, open(os.path.join(OUT, f"trapped_{tag}_{int(E_keV)}keV.json"), "w"), indent=1)


# ----------------------------------------------------------------------------- banana widths
def midplane_crossings(t, R, Z, vpar, Zax, Rax):
    """Outboard crossings of Z = Zax for one particle: list of (t, R, vpar)."""
    z = Z - Zax
    i = np.where((z[:-1] * z[1:] < 0))[0]
    out = []
    for k in i:
        fr = z[k] / (z[k] - z[k + 1])
        Rc = R[k] + fr * (R[k + 1] - R[k])
        if Rc > Rax:
            out.append((t[k] + fr * (t[k + 1] - t[k]), Rc, vpar[k] + fr * (vpar[k + 1] - vpar[k])))
    return out


def predicted_other_leg(f, R1, vpar0, mu, E):
    """Midplane radius of the opposite leg from exact conservation of E, mu, P_phi
    (semi-analytic, no orbit integration). Returns the root nearest R1."""
    Zax = f.Z_axis
    P0 = gc_invariants(f, np.array([R1]), np.array([Zax]), np.array([vpar0]), mu)[1][0]
    sgn = -np.sign(vpar0)

    def g(Rr):
        Rr = np.atleast_1d(Rr)
        B, bR, bP, bZ = f.gc_terms(Rr, np.full(Rr.shape, Zax))[:4]
        w = 2 * (E - mu * B) / m
        vp = sgn * np.sqrt(np.maximum(w, 0))
        return np.where(w >= 0, m * vp * Rr * bP + Q * f.psi(Rr, np.full(Rr.shape, Zax)) - P0, np.nan)
    Rg = np.linspace(f.R_axis + 0.01, f.Rb.max() - 0.01, 6000)
    gv = g(Rg)
    ok = np.isfinite(gv[:-1]) & np.isfinite(gv[1:]) & (np.sign(gv[:-1]) != np.sign(gv[1:]))
    roots = [brentq(lambda r: float(g(r)[0]), Rg[k], Rg[k + 1], xtol=1e-12) for k in np.where(ok)[0]]
    if not roots:
        return np.nan
    roots = np.array(roots)
    return float(roots[np.argmin(np.abs(roots - R1))])


def run_banana(tag, nsteps=8000, step_m=0.2, xs=(0.1, 0.3, 0.6)):
    f = ShapedField(os.path.join(OUT, f"eq_{tag}.npz"))
    xs = list(xs)
    fr = [0.3, 0.6, 0.9]
    infos = {x: surface_info(f, x) for x in xs}
    allrows = []
    for E_keV in (10.0, 100.0):
        E = E_keV * KEV
        v = np.sqrt(2 * E / m)
        P = [(x, a, s) for x in xs for a in fr for s in (1, -1)]
        R = np.array([infos[x]["R_launch"] for x, a, s in P])
        lamc = np.array([infos[x]["ft_local_pred"] for x, a, s in P])
        lam = np.array([s * a for x, a, s in P]) * lamc
        Z = np.full(R.size, f.Z_axis)
        B = f.Bmag(R, Z)
        vpar = lam * v
        mu = m * (v * v - vpar ** 2) / (2 * B)
        dt = step_m / v
        t0 = time.time()
        res = gc_push(f, R, np.zeros_like(R), Z, vpar, mu, m, Q, dt, nsteps, save_every=2)
        E_t, P_t = gc_invariants(f, res["R"], res["Z"], res["vpar"], mu[None, :])
        for j, (x, a, s) in enumerate(P):
            cr = midplane_crossings(res["t"], res["R"][:, j], res["Z"][:, j], res["vpar"][:, j], f.Z_axis, f.R_axis)
            flips = np.sum(np.diff(np.sign(res["vpar"][:, j])) != 0)
            opp = [c for c in cr if np.sign(c[2]) != s]
            same = [c for c in cr if np.sign(c[2]) == s and c[0] > 1e-12]
            W = abs(opp[0][1] - R[j]) if opp else np.nan
            BR_, Bp_, BZ_ = f.B_cyl(np.array([R[j]]), np.array([f.Z_axis]))
            Bpol = float(np.hypot(BR_[0], BZ_[0]))
            W1 = 2 * m * abs(vpar[j]) / (Q * Bpol)
            Rpred = predicted_other_leg(f, R[j], vpar[j], mu[j], E)
            row = dict(tag=tag, E_keV=E_keV, psiN=x, lam_over_lamc=a, sign_vpar=int(s),
                       lam=float(lam[j]), R_launch=float(R[j]), Bpol_launch=Bpol,
                       trapped=bool(flips >= 1), n_vpar_flips=int(flips),
                       width_gc_m=float(W), width_first_order_m=float(W1),
                       width_invariants_m=float(abs(Rpred - R[j])),
                       ratio_gc_to_first_order=float(W / W1),
                       return_R_err_m=float(abs(same[0][1] - R[j])) if same else None,
                       max_rel_dE=float(np.max(np.abs(E_t[:, j] / E_t[0, j] - 1))),
                       max_dPphi_over_Qpsiax=float(np.max(np.abs(P_t[:, j] - P_t[0, j])) / (Q * abs(f.psi_axis))),
                       bounce_time_s=float(2 * (opp[0][0])) if opp else None)
            allrows.append(row)
            print(json.dumps(row), flush=True)
        print("runtime", time.time() - t0, flush=True)
        if E_keV == 100.0 or E_keV == 10.0:
            np.savez_compressed(os.path.join(OUT, f"banana_traj_{tag}_{int(E_keV)}keV.npz"),
                                t=res["t"][::4], R=res["R"][::4], Z=res["Z"][::4], vpar=res["vpar"][::4],
                                psiN=np.array([p[0] for p in P]), frac=np.array([p[1] for p in P]),
                                sign=np.array([p[2] for p in P]))
    json.dump(dict(tag=tag, delta=f.delta, surfaces=list(infos.values()), rows=allrows),
              open(os.path.join(OUT, f"banana_{tag}.json"), "w"), indent=1)


# ----------------------------------------------------------------------------- full orbit
def run_fullorbit(tag, x=0.3, frac=0.6, n_bounce=1.3, ppg=25):
    """A few full-orbit (Boris) deuterons launched from the same guiding-center state as
    the GC runs (outboard midplane, psiN = x, lambda = +frac * lambda_c), 10 and 100 keV."""
    f = ShapedField(os.path.join(OUT, f"eq_{tag}.npz"))
    s = surface_info(f, x)
    out = []
    for E_keV, Tb_guess in ((100.0, None), (10.0, None)):
        E = E_keV * KEV
        v = np.sqrt(2 * E / m)
        Rl = s["R_launch"]
        Bl = s["B_launch"]
        lam = frac * s["ft_local_pred"]
        vpar, vperp = lam * v, v * np.sqrt(1 - lam ** 2)
        # GC reference for the bounce time and width
        mu = m * vperp ** 2 / (2 * Bl)
        dtg = 0.2 / v
        g = gc_push(f, np.array([Rl]), np.zeros(1), np.array([f.Z_axis]), np.array([vpar]), np.array([mu]),
                    m, Q, dtg, 8000, save_every=1)
        cr = midplane_crossings(g["t"], g["R"][:, 0], g["Z"][:, 0], g["vpar"][:, 0], f.Z_axis, f.R_axis)
        opp = [c for c in cr if c[2] < 0]
        Tb = 2 * opp[0][0]
        W_gc = abs(opp[0][1] - Rl)
        Omega = Q * Bl / m
        dt = 2 * np.pi / Omega / ppg
        nsteps = int(n_bounce * Tb / dt)
        Xgc = np.array([[Rl, 0.0, f.Z_axis]])
        xs_, vs_ = fo_from_gc(f, Xgc, np.array([vpar]), np.array([vperp]), np.array([0.0]), m, Q)
        t0 = time.time()
        rec = dict(t=[], E=[], mu=[], P=[], R=[], Z=[], vpar=[])

        def on_save(t, xh, vh):
            X, Y, Zc = xh[:, 0], xh[:, 1], xh[:, 2]
            Bx, By, Bz = f.B_cart(X, Y, Zc)
            Bm = np.sqrt(Bx * Bx + By * By + Bz * Bz)
            v2 = (vh * vh).sum(-1)
            vp = (vh[:, 0] * Bx + vh[:, 1] * By + vh[:, 2] * Bz) / Bm
            Rr = np.hypot(X, Y)
            vphi = (X * vh[:, 1] - Y * vh[:, 0]) / Rr
            gcp = guiding_center_from_fo(f, xh, vh, m, Q)
            Rg = np.hypot(gcp[:, 0], gcp[:, 1])
            rec["t"].append(t); rec["E"].append(0.5 * m * v2[0])
            rec["mu"].append(m * (v2[0] - vp[0] ** 2) / (2 * Bm[0]))
            rec["P"].append(m * Rr[0] * vphi[0] + Q * f.psi(Rr, Zc)[0])
            rec["R"].append(Rg[0]); rec["Z"].append(gcp[0, 2]); rec["vpar"].append(vp[0])

        boris_push(f, xs_, vs_, m, Q, dt, nsteps, save_every=5, on_save=on_save)
        r = {k: np.array(vv) for k, vv in rec.items()}
        crf = midplane_crossings(r["t"], r["R"], r["Z"], r["vpar"], f.Z_axis, f.R_axis)
        oppf = [c for c in crf if c[2] < 0]
        # mu: compare averages over the first and last gyro-averaged 10% windows
        nw = max(1, len(r["mu"]) // 10)
        mu_rel_osc = float((r["mu"].max() - r["mu"].min()) / r["mu"].mean())
        row = dict(tag=tag, E_keV=E_keV, psiN=x, lam=float(lam), dt_s=dt, steps_per_gyration=ppg,
                   nsteps=nsteps, t_end_s=float(r["t"][-1]), bounce_time_gc_s=float(Tb),
                   width_gc_m=float(W_gc), width_fo_m=float(abs(oppf[0][1] - Rl)) if oppf else None,
                   width_first_order_m=float(2 * m * abs(vpar) / (Q * s["Bpol_launch"])),
                   max_rel_dE=float(np.max(np.abs(r["E"] / r["E"][0] - 1))),
                   mu_rel_oscillation_pk2pk=mu_rel_osc,
                   mu_rel_drift_windows=float(r["mu"][-nw:].mean() / r["mu"][:nw].mean() - 1),
                   max_dPphi_over_Qpsiax=float(np.max(np.abs(r["P"] - r["P"][0])) / (Q * abs(f.psi_axis))),
                   runtime_s=time.time() - t0)
        out.append(row)
        print(json.dumps(row), flush=True)
        np.savez_compressed(os.path.join(OUT, f"fo_{tag}_{int(E_keV)}keV.npz"),
                            **{k: vv[::4] for k, vv in r.items()},
                            gcR=g["R"][::4, 0], gcZ=g["Z"][::4, 0], gct=g["t"][::4])
    json.dump(out, open(os.path.join(OUT, f"fullorbit_{tag}.json"), "w"), indent=1)


if __name__ == "__main__":
    mode, tag = sys.argv[1], sys.argv[2]
    if mode == "trapped":
        E = float(sys.argv[3])
        n = int(sys.argv[4]) if len(sys.argv) > 4 else 150
        ns = int(sys.argv[5]) if len(sys.argv) > 5 else 6000
        run_trapped(tag, E, n, ns)
    elif mode == "banana":
        xs = [float(a) for a in sys.argv[3:]] or (0.1, 0.3, 0.6)
        run_banana(tag, xs=xs)
    elif mode == "fullorbit":
        run_fullorbit(tag)
