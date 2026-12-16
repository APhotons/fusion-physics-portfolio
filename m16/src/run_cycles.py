"""run_cycles.py : sawtooth cycles in the cylinder built from the Module 2 q profile.

Assumptions (stated in the writeup):
  * cylinder: a = area-equivalent radius of the Module 2 boundary, R0 = 6.2 m, B0 = 5.3 T;
    initial psi from B_theta = r B0 / (R0 q_Module2(r)); total current held fixed.
  * Te_ss(r) = Tf + (Te0 - Tf)(1 - (r/a)^2)^alpha, Te0 = 20 keV, Tf = 1 keV (assumed), with
    alpha chosen so the Spitzer steady state (uniform E, j ~ Te^1.5) at the Module 2
    cylinder current has q0 = 0.875, the Module 2 value. Cycles start from that relaxed
    state (START=steady, default) or from the Module 2 profile itself (START=m2).
  * Spitzer eta, Z = 1, lnLambda = 17; no neoclassical (trapped-particle) correction.
  * heat: dT/dt = chi Lap(T) + S, chi = 1 m^2/s (assumed), S holds Te_ss as steady state.
  * crash: Kadomtsev reconnection whenever q0 < 1 - dq_trig.
usage: python run_cycles.py tag dq_trig chi ncrash tmax
"""
import os, sys, json, time
import numpy as np
from scipy.interpolate import PchipInterpolator
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from sawlib import *

OUT = os.path.join(HERE, "..", "out")
tag = sys.argv[1] if len(sys.argv) > 1 else "base"
DQ = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
CHI = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
NCRASH = int(sys.argv[4]) if len(sys.argv) > 4 else 5
TMAX = float(sys.argv[5]) if len(sys.argv) > 5 else 2000.0
N = int(os.environ.get("NGRID", 600)); DTS = float(os.environ.get("DTSCALE", 1.0)); B0, R0, TE0, TFLOOR = 5.3, 6.2, 20.0, 1.0

m2 = np.load(os.path.join(OUT, "q_module2.npz"))
qf = PchipInterpolator(m2["rho"], m2["q"])
g = Grid(float(m2["a_eq"]), N); r = g.r
q_init = qf(r)
psi = psi_from_q(r, q_init, B0, R0)
psi_M2 = psi.copy()
Ba = np.gradient(psi, r, edge_order=2)[-1]
I_cyl = 2 * np.pi * g.a * Ba / MU0

def steady(alpha):
    """Spitzer steady state at fixed total current for Te = Tf + (Te0 - Tf)(1 - x^2)^alpha."""
    Te = TFLOOR + (TE0 - TFLOOR) * (1 - (r / g.a)**2) ** alpha
    jn = (Te / Te[0]) ** 1.5                       # j/j0 = (eta0/eta)
    Iint = np.concatenate([[0], np.cumsum(0.5 * (jn[1:] * r[1:] + jn[:-1] * r[:-1]) * np.diff(r))])
    mu0j0 = g.a * Ba / Iint[-1]                    # B_theta(a) = mu0 j0 Iint(a) / a
    Bth = np.zeros_like(r); Bth[1:] = mu0j0 * Iint[1:] / r[1:]
    q = np.empty_like(r); q[1:] = r[1:] * B0 / (R0 * Bth[1:]); q[0] = 2 * B0 / (R0 * mu0j0)
    return Te, q

lo, hi = 0.1, 10.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if steady(mid)[1][0] > q_init[0]: lo = mid
    else: hi = mid
ALPHA = 0.5 * (lo + hi)
T_ss, q_ss = steady(ALPHA)
q0_ss = q_ss[0]
START = os.environ.get("START", "steady")
if START == "steady":
    psi = psi_from_q(r, q_ss, B0, R0)
T = T_ss.copy()
dif = Diffusion(g, Ba); heat = Heat(g, CHI, T_ss)
t = 0.0; trace = []; crashes = []; snaps = {}
t_last = 0.0; t0 = time.time()

def record():
    trace.append((t, float(q_of_psi(g, psi, B0, R0)[0]), float(T[0])))

def do_crash(label):
    global psi, T, t_last
    q_pre = q_of_psi(g, psi, B0, R0)
    T_pre = T.copy(); psi_pre = psi.copy()
    psi, T, info = kadomtsev(g, psi, T, B0, R0)
    q_post = q_of_psi(g, psi, B0, R0)
    i1 = np.searchsorted(r, info["r1"])
    dqdr = np.gradient(q_pre, r)
    s1 = float(np.interp(info["r1"], r, r * dqdr / q_pre))
    eta0 = float(spitzer_eta(T_pre[0]))
    info.update(t=t, ramp_time=t - t_last if crashes else None, q0_pre=float(q_pre[0]),
                q0_post=float(q_post[0]), T0_pre=float(T_pre[0]), T0_post=float(T[0]),
                shear_at_r1=s1, eta0_pre=eta0,
                tauR_classic_s=float(MU0 * info["r1"]**2 / eta0))
    crashes.append(info)
    if len(crashes) <= 2 or label:
        snaps[f"c{len(crashes)}"] = dict(q_pre=q_pre, q_post=q_post, T_pre=T_pre, T_post=T.copy())
    t_last = t
    print(f"crash {len(crashes)} t={t:.2f}s q0_pre={info['q0_pre']:.4f} r1={info['r1']:.3f} "
          f"rmix={info['r_mix']:.3f} T0 {info['T0_pre']:.2f}->{info['T0_post']:.2f} keV "
          f"ramp={info['ramp_time']}", flush=True)

record()
do_crash("first")        # Module 2 profile has q0 = 0.875 < 1: crash at t = 0
record()
while t < TMAX and len(crashes) < NCRASH + 1:
    dt = DTS * (0.005 if (t - t_last) < 2.0 else 0.05)
    D = spitzer_eta(T) / MU0
    psi = dif.step(psi, D, dt)
    T = heat.step(T, dt)
    t += dt
    record()
    if trace[-1][1] < 1 - DQ:
        do_crash("")
        record()
trace = np.array(trace)
ramps = [c["ramp_time"] for c in crashes[1:]]
summary = dict(tag=tag, start=START, Te_alpha=ALPHA, r1_steady=float(np.interp(1.0, q_ss, r)), dq_trig=DQ, chi=CHI, N=N, Te0_keV=TE0, Te_floor_keV=TFLOOR,
               a_eq_m=g.a, I_cyl_MA=I_cyl / 1e6, q0_initial=float(q_init[0]),
               q0_spitzer_steady_state=float(q0_ss), n_crashes=len(crashes),
               ramp_times_s=ramps, crashes=crashes, wall_s=time.time() - t0)
np.savez(os.path.join(OUT, f"cycles_{tag}.npz"), trace=trace, r=r, T_ss=T_ss, q_init=q_init,
         q_ss=q_ss, **{f"{k}_{kk}": vv for k, v in snaps.items() for kk, vv in v.items()})
json.dump(summary, open(os.path.join(OUT, f"cycles_{tag}.json"), "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in summary.items() if k != "crashes"}, indent=1, default=float))
