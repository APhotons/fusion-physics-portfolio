"""Thermal-population run with the full test-particle operator (Module 11b).
python3 chi_scan.py NUSTAR_I N [TMULT] -> ../runs_b/chi_<nustar>.json/.npz

Population: N deuterons, Maxwellian energies at T = 1 keV, isotropic pitch,
uniform poloidal angle on r = 0.25 m. Background: Maxwellian deuterons, T = 1 keV.
Collisionality convention (stated in the writeup):
  nu_ii = 1/tau_i (Braginskii) = 0.532 nu_hat
  nu*_i = nu_ii q R0 / (eps^1.5 v_T),  v_T = sqrt(2T/m)
Estimators (r* = canonical radius, changes only through collisions):
  D_part = (1/2) d/dt <dr*^2>
  chi    = (1/(2t)) <X_A X_S> slope, X_S = sum_k S_k dr*_k, X_A = sum_k A_k dr*_k,
           S = x^2 - 3/2, A = x^2 - 5/2 at each saved increment (midpoint x^2)
  chi_frozen = (1/2) d/dt <(x0^2-3/2)(x0^2-5/2) dr*^2>  (initial-energy weights)
"""
import json, sys, time, math
import numpy as np
import fullop as fo
import orbits as ob

nustar = float(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
tmult = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
mode = int(sys.argv[4]) if len(sys.argv) > 4 else 2
tag = '' if mode == 2 else '_pitchonly'
tok = fo.TOK; r0 = 0.25; T_J = ob.KEV
vT = math.sqrt(2 * T_J / fo.M)
eps = r0 / tok.R0; q = float(tok.q_of_r(r0))
nu_ii = nustar * eps ** 1.5 * vT / (q * tok.R0)
nuh = nu_ii / fo.BRAG_OVER_NUHAT
dt = 2.5e-7
T = tmult / nuh
nsteps = int(math.ceil(T / dt))
nsave = 400
every = max(1, nsteps // nsave)
rng = np.random.default_rng(int(1000 * nustar) + 17)
th = rng.uniform(0, 2 * np.pi, N); lam = rng.uniform(-1, 1, N)
E = rng.gamma(1.5, 1.0, N) * T_J
R = tok.R0 + r0 * np.cos(th); Z = r0 * np.sin(th)
B = tok.Bmag(R, Z)
v = np.sqrt(2 * E / fo.M)
vpar = lam * v; mu = fo.M * v * v * (1 - lam ** 2) / (2 * B)
t0 = time.time()
RS, RG, XE = fo.push_collide(R, Z, vpar, mu, fo.M, fo.QC, tok.R0, tok.a, tok.B0, tok.q0,
                             tok.dq, T_J, nuh, dt, nsteps, every, 100000 * int(1000 * nustar) + 1, mode)
wall = time.time() - t0
t = np.arange(RS.shape[0]) * every * dt
RS = RS.astype(np.float64); XE = XE.astype(np.float64)
dR = np.diff(RS, axis=0)
x2m = 0.5 * (XE[1:] + XE[:-1])
x2l = XE[:-1]


def pieces(x2):
    XS = np.vstack([np.zeros(N), np.cumsum((x2 - 1.5) * dR, axis=0)])
    XA = np.vstack([np.zeros(N), np.cumsum((x2 - 2.5) * dR, axis=0)])
    return XS, XA


XSm, XAm = pieces(x2m)
RG = RG.astype(np.float64)
dRr = np.diff(RG, axis=0)
XSr = np.vstack([np.zeros(N), np.cumsum((x2m - 1.5) * dRr, axis=0)])
XAr = np.vstack([np.zeros(N), np.cumsum((x2m - 2.5) * dRr, axis=0)])
XSrl = np.vstack([np.zeros(N), np.cumsum((x2l - 1.5) * dRr, axis=0)])
XArl = np.vstack([np.zeros(N), np.cumsum((x2l - 2.5) * dRr, axis=0)])
dg = RG - RG[0]
XSl, XAl = pieces(x2l)
d = RS - RS[0]
w0 = (XE[0] - 1.5) * (XE[0] - 2.5)
sel = t >= t[-1] / 3


def slope(y):            # y: (nt,) mean curve -> half slope
    return 0.5 * np.polyfit(t[sel], y[sel], 1)[0]


P = dict(D=d ** 2, chi=XSm * XAm, chi_left=XSl * XAl, chi_frozen=w0[None, :] * d ** 2,
         Gamma_T=XSm * d, D_r=dg ** 2, chi_r=XSr * XAr, chi_r_left=XSrl * XArl)


def estimates(wts):
    return {k: slope(v @ wts / wts.sum()) for k, v in P.items()}


est = estimates(np.ones(N))
bs = [estimates(np.bincount(rng.integers(0, N, N), minlength=N).astype(float)) for _ in range(200)]
err = {k + "_err": float(np.std([b[k] for b in bs])) for k in est}
# normalizations
Om = fo.QC * tok.B0 / fo.M
rhoT = vT / Om
unit_nuhat = q ** 2 * rhoT ** 2 * nuh / eps ** 1.5
meta = dict(nustar_i=nustar, collide_mode=mode, nu_ii=nu_ii, nu_hat=nuh, N=N, dt=dt, T=T, nsteps=nsteps,
            t_over_nuhat=T * nuh, fit_from=float(t[-1] / 3), wall_s=wall, eps=eps, q=q,
            vT=vT, rhoT=rhoT, unit_q2rho2nuhat_eps15=unit_nuhat,
            mean_x2_final=float(XE[-1].mean()), mean_x2_initial=float(XE[0].mean()),
            r_max=float(RG.max()),
            rms_dr_end=float(d[-1].std()), **{k: float(v) for k, v in est.items()}, **err)
np.savez_compressed(f"../runs_b/chi_{nustar:g}{tag}.npz", t=t,
                    D_curve=(d ** 2).mean(1), chi_curve=(XSm * XAm).mean(1),
                    chi_frozen_curve=P['chi_frozen'].mean(1),
                    chi_r_curve=P['chi_r'].mean(1), chi_left_curve=P['chi_left'].mean(1), xe_mean=XE.mean(1))
json.dump(meta, open(f"../runs_b/chi_{nustar:g}{tag}.json", "w"), indent=1)
print(json.dumps(meta))
