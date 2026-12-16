"""run_study.py : Module 14 tearing-mode study. Writes out/study.json (all numbers).
Sections: validation (sharp step analytic), convergence (eps, RK4 grid, smoothing width,
profile-fit order), Wesson nu scan, Module 2 mappings, Rutherford island saturation."""
import os, sys, json, time
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from tearing import (Profile, wesson, smoothed_step, step_analytic, delta_prime,
                     delta_prime_extrap, delta_prime_rk4, delta_prime_w)
import m2profile
OUT = os.path.join(os.path.dirname(HERE), "out")
T0 = time.time()
R = {}
INF = np.inf

def dp(p, m, n, b):
    D, rs, raw = delta_prime_extrap(p, m, n, b)
    return None if D is None else dict(rs=rs, Dprs=D)

# ------------------------------------------------------------------ 1. validation
val = dict(cases=[], width_conv=[], eps_conv=[], rk4_conv=[])
for (m, n, qc, r1, b) in [(2, 1, 1.2, 0.5, INF), (2, 1, 1.2, 0.5, 1.0), (3, 2, 1.2, 0.5, INF),
                          (2, 1, 0.9, 0.5, INF), (2, 1, 1.5, 0.6, INF), (3, 2, 0.8, 0.5, 1.0)]:
    an, rs = step_analytic(m, n, qc, r1, b)
    p = smoothed_step(qc, r1, 1e-3)
    D, rsn, _ = delta_prime_extrap(p, m, n, b)
    val["cases"].append(dict(m=m, n=n, qc=qc, r1=r1, wall=("none" if np.isinf(b) else b),
                             analytic=an, numeric_w1e3=D, rel_err=(D - an) / abs(an)))
# analytic curve vs qc for the figure (2/1 no wall, r1 = 0.5)
qcs = np.linspace(0.55, 1.9, 28)
val["curve_qc"] = qcs.tolist()
val["curve_analytic"] = [step_analytic(2, 1, q, 0.5)[0] for q in qcs]
val["curve_numeric"] = [delta_prime_extrap(smoothed_step(q, 0.5, 1e-3), 2, 1, INF)[0] for q in qcs[::3]]
val["curve_numeric_qc"] = qcs[::3].tolist()
an, _ = step_analytic(2, 1, 1.2, 0.5)
for w in [3e-2, 1e-2, 3e-3, 1e-3, 3e-4]:
    D = delta_prime_extrap(smoothed_step(1.2, 0.5, w), 2, 1, INF)[0]
    val["width_conv"].append(dict(width=w, Dprs=D, abs_err=abs(D - an)))
# eps and RK4-grid convergence on a smooth case (Wesson nu = 2, qa = 3.36, 2/1, no wall)
pw = wesson(2.0, 3.36)
ref, rs, _ = delta_prime_extrap(pw, 2, 1, INF)
val["smooth_ref"] = dict(profile="Wesson nu=2 qa=3.36", m=2, n=1, Dprs_extrap=ref, rs=rs)
for e in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6]:
    D = delta_prime(pw, 2, 1, INF, eps=e, rs=rs)
    val["eps_conv"].append(dict(eps=e, Dprs=D, abs_diff_from_extrap=abs(D - ref)))
for N in [50, 100, 200, 400, 800, 1600, 3200]:
    D = delta_prime_rk4(pw, 2, 1, N, INF, eps=1e-4)
    val["rk4_conv"].append(dict(N=N, Dprs=D))
val["rk4_eps"] = 1e-4
val["adaptive_eps1e-4"] = delta_prime(pw, 2, 1, INF, eps=1e-4, rs=rs)
R["validation"] = val
print("validation done", time.time() - T0, flush=True)

# ------------------------------------------------------------------ 2. Wesson scan
scan = {}
nus = np.round(np.r_[np.arange(0.8, 2.0, 0.1), np.arange(2.0, 8.01, 0.25)], 3)
for qa in [3.36, 3.0]:
    rows = []
    for nu in nus:
        p = wesson(float(nu), qa)
        row = dict(nu=float(nu), q0=qa / (nu + 1))
        for (m, n) in [(2, 1), (3, 2)]:
            for tag, b in [("nowall", INF), ("wall1.2", 1.2), ("wall1.0", 1.0)]:
                row[f"{m}{n}_{tag}"] = dp(p, m, n, b)
        rows.append(row)
    scan[str(qa)] = rows
    print("scan", qa, time.time() - T0, flush=True)
R["wesson_scan"] = scan

# marginal nu (Delta' = 0) by interpolation
def marginal(rows, key):
    xs, ys = [], []
    for r in rows:
        if r[key] is not None:
            xs.append(r["nu"]); ys.append(r[key]["Dprs"])
    xs, ys = np.array(xs), np.array(ys)
    s = np.where((ys[:-1] > 0) & (ys[1:] <= 0))[0]
    if len(s) == 0:
        return None
    i = s[0]
    nu_c = xs[i] + (xs[i + 1] - xs[i]) * ys[i] / (ys[i] - ys[i + 1])
    return nu_c
R["wesson_marginal"] = {qa: {k: (None if (v := marginal(rows, k)) is None else dict(nu=v, q0=float(qa) / (v + 1)))
                             for k in ["21_nowall", "21_wall1.2", "21_wall1.0", "32_nowall", "32_wall1.2", "32_wall1.0"]}
                        for qa, rows in scan.items()}

# ------------------------------------------------------------------ 3. Module 2 mappings
m2 = {}
d = json.load(open(os.path.join(OUT, "m2_q_rho.json")))
dc = json.load(open(os.path.join(OUT, "m2_current_rho.json")))
q0, qedge, q95 = d["q0"], d["q"][-1], d["q95"]
# Mapping A: keep q(rho) exactly (fit order K = 8); current from cylindrical Ampere law
pA, infoA = m2profile.fit(8)
# Mapping B: keep the Module 2 current shape I(rho)/Ip, scale so q(rho95) = q95
rhoc, Ic = np.array(dc["rho"]), np.array(dc["I_over_Ip"])
psiN_c = np.array(dc["psiN"])
rho95 = float(np.interp(0.95, psiN_c, rhoc))
K = 8; ks = np.arange(1, K + 1)
A_ = np.vstack([rhoc[1:] ** (2 * k) for k in ks]).T
c = np.linalg.lstsq(A_, Ic[1:], rcond=None)[0]
Ifit = lambda x: sum(ci * np.asarray(x, float) ** (2 * k) for ci, k in zip(c, ks))
Q = q95 * float(Ifit(rho95)) / rho95 ** 2          # q_B(rho) = Q rho^2 / I(rho)
def qB(x):
    x = np.asarray(x, float)
    return np.where(x < 1e-6, Q / c[0], Q * x ** 2 / np.where(x < 1e-6, 1, Ifit(x)))
JB = lambda x: (1 / Q) * sum(2 * k * ci * np.asarray(x, float) ** (2 * k - 2) for ci, k in zip(c, ks))
dJB = lambda x: (1 / Q) * sum(2 * k * (2 * k - 2) * ci * np.asarray(x, float) ** (2 * k - 3) for ci, k in zip(c, ks))
pB = Profile(qB, JB, dJB, "Module2 mapping B")
nu_eq = qedge / q0 - 1
pW = wesson(nu_eq, qedge)
maps = {"A_q_preserving": (pA, dict(desc="cylinder keeps Module 2 q(rho) exactly; j from cylindrical Ampere law",
                                     q0=q0, q_edge=qedge, fit=infoA, J_edge_over_J0=float(pA.J(1.0) / pA.J(0.0)))),
        "B_current_shape": (pB, dict(desc="cylinder keeps Module 2 enclosed-current shape I(rho)/Ip; q scaled so q(rho95)=q95",
                                     q0=float(qB(0.0)), q_edge=float(qB(1.0)), rho95=rho95,
                                     J_edge_over_J0=float(JB(1.0) / JB(0.0)),
                                     I_fit_max_abs_resid=float(np.abs(Ifit(rhoc) - Ic).max()))),
        "W_wesson_equiv": (pW, dict(desc="Wesson (1-r^2)^nu with same q0 and q_edge", nu=nu_eq, q0=q0, q_edge=qedge))}
for name, (p, info) in maps.items():
    out = dict(info=info)
    for (m, n) in [(2, 1), (3, 2)]:
        for tag, b in [("nowall", INF), ("wall1.2", 1.2), ("wall1.0", 1.0)]:
            out[f"{m}{n}_{tag}"] = dp(p, m, n, b)
    m2[name] = out
# fit-order sensitivity for mapping A
m2["A_fit_order_sensitivity"] = []
for Kf in [5, 6, 7, 8, 9, 10]:
    p, info = m2profile.fit(Kf)
    m2["A_fit_order_sensitivity"].append(dict(K=Kf, rms_q_resid=info["rms_q_resid"],
                                              d21=dp(p, 2, 1, INF)["Dprs"], d32=dp(p, 3, 2, INF)["Dprs"]))
# profiles for plotting
x = np.linspace(0, 1, 201)
m2["plot"] = dict(r=x.tolist(), **{f"{k}_q": v[0].q(x).tolist() for k, v in maps.items()},
                  **{f"{k}_J": v[0].J(x).tolist() for k, v in maps.items()},
                  data_rho=d["rho"], data_q=d["q"])
R["module2"] = m2
print("module2 done", time.time() - T0, flush=True)

# ------------------------------------------------------------------ 4. Rutherford saturation
MU0 = 4e-7 * np.pi
a_eff = d["a_eff_m"]
Te_keV, lnL = 5.0, 17.0
eta = 1.65e-9 * lnL / Te_keV ** 1.5         # Spitzer-like parallel resistivity, Ohm m (Wesson, Tokamaks)
isl = dict(model="dw/dt = 1.22 (eta/mu0) Delta'(w), Delta'(w) = Delta'(0) - alpha w",
           a_eff_m=a_eff, a_midplane_m=d["a"], Te_keV_assumed=Te_keV, lnLambda=lnL, eta_Ohm_m=eta,
           Delta_w_definition="Delta'(w) r_s = r_s [psi'/psi](r_s + w/2) - r_s [psi'/psi](r_s - w/2)", cases={})
for name in ["A_q_preserving", "B_current_shape", "W_wesson_equiv"]:
    p = maps[name][0]
    for tag, b in [("nowall", INF), ("wall1.0", 1.0)]:
        rs = p.rs(2, 1)
        D0 = m2[name][f"21_{tag}"]["Dprs"]
        wmax = min(0.4, 2 * (1 - rs) - 0.01, 2 * rs - 0.01)
        ws = np.linspace(0.004, wmax, 40)
        Dw = np.array([delta_prime_w(p, 2, 1, w, b, rs=rs) for w in ws])
        # linear fit over w/a <= 0.06 constrained through Delta'(0)
        sel = ws <= 0.06
        alpha_n = -np.sum((Dw[sel] - D0) * ws[sel]) / np.sum(ws[sel] ** 2)   # Delta' r_s = D0 - alpha_n w/a
        case = dict(rs=rs, Dprs0=D0, w_over_a=ws.tolist(), Dprs_w=Dw.tolist(), alpha_n=alpha_n)
        if D0 > 0 and alpha_n > 0:
            wsat_n = D0 / alpha_n
            idx = np.where(np.sign(Dw[:-1]) != np.sign(Dw[1:]))[0]
            wroot = None
            if len(idx):
                i = idx[0]; wroot = float(ws[i] + (ws[i + 1] - ws[i]) * Dw[i] / (Dw[i] - Dw[i + 1]))
            # physical units: Delta' = Dprs/(rs a), alpha = alpha_n/(rs a^2)
            Dp0 = D0 / (rs * a_eff); alpha = alpha_n / (rs * a_eff ** 2)
            f = lambda t, w: 1.22 * eta / MU0 * (Dp0 - alpha * w)
            tau = MU0 / (1.22 * eta * alpha)
            tt = np.linspace(0, 5 * tau, 300)
            sol = solve_ivp(f, (0, tt[-1]), [1e-3], t_eval=tt, rtol=1e-9)
            case.update(wsat_over_a_linear=wsat_n, wsat_cm_linear=100 * wsat_n * a_eff,
                        w_root_over_a=wroot, w_root_cm=(None if wroot is None else 100 * wroot * a_eff),
                        Delta_prime0_per_m=Dp0, alpha_per_m2=alpha, tau_s=tau,
                        t_s=sol.t.tolist(), w_cm=(100 * sol.y[0]).tolist(),
                        wsat_valid_linear=bool(wsat_n < wmax))
        isl["cases"][f"{name}|{tag}"] = case
R["island"] = isl
R["runtime_s"] = time.time() - T0
json.dump(R, open(os.path.join(OUT, "study.json"), "w"), indent=1, default=float)
print("done", R["runtime_s"])
