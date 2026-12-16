"""validate.py : (b) q from the spline field vs Module 2's q profile; (c1) the Mercier formula
in an analytic screw-pinch (cylinder) vs the Suydam hand formula; (c2) the full toroidal
Mercier code on a large-aspect-ratio circular GS equilibrium vs the circular large-aspect-ratio
Mercier hand formula with the (1 - q^2) factor. Writes out/validation.json."""
from pathlib import Path as _PortfolioPath
import os, sys, json, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(os.path.dirname(HERE), "out")
import mhd_local as ml
from field import ShapedField
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium

MU0 = ml.MU0
val = {}

# ---------------- (b) q and shear from the spline field vs Module 2 ----------------
M2 = str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/out')
for tag in ("pos", "neg"):
    fld = ShapedField(os.path.join(M2, f"eq_{tag}.npz"))
    v = ml.from_field(fld)
    xq, qm2 = fld.d["xq"], fld.d["q"]
    q_me = ml.surface_q(v, xq, ntheta=512)
    m = xq <= 0.95
    rel = np.abs(q_me[m] / qm2[m] - 1)
    # shear d ln q / d psiN on both
    sh_me = CubicSpline(xq, q_me)(xq, 1) / q_me
    sh_m2 = CubicSpline(xq, qm2)(xq, 1) / qm2
    mm = (xq >= 0.1) & (xq <= 0.95)
    val[f"q_match_{tag}"] = dict(max_rel_err_q_psiN_le_0p95=float(rel.max()),
                                 q95_module2=float(fld.q95_m2),
                                 q95_this_code=float(ml.surface_q(v, [0.95])[0]),
                                 max_abs_diff_dlnq_dpsiN_0p1_to_0p95=float(np.abs(sh_me[mm] - sh_m2[mm]).max()),
                                 note="Module 2 q from gs_solver.q_profile on the solver spline; this code re-traces "
                                      "the saved npz with the Module 3 ShapedField spline.")
    print(tag, val[f"q_match_{tag}"], flush=True)

# ---------------- (c1) cylinder: LJ Mercier vs Suydam ----------------
R0c, B00 = 5.0, 3.0
r = np.linspace(0.02, 1.0, 400)
qprof = 0.9 * (1 + 2.0 * r ** 2)
p0 = 2.0e5
p = p0 * (1 - r ** 2) ** 2
pr = p0 * 2 * (1 - r ** 2) * (-2 * r)
# iterate: B_theta = r Bz/(R0 q); d(Bz^2)/dr = -2 mu0 p' - (2 Btheta/r)(r Btheta)'
Bz = np.full_like(r, B00)
for _ in range(50):
    Bt = r * Bz / (R0c * qprof)
    rBt = r * Bt
    dBz2 = -2 * MU0 * pr - 2 * Bt / r * CubicSpline(r, rBt)(r, 1)
    Bz2 = B00 ** 2 + cumulative_trapezoid(dBz2, r, initial=0) - np.trapezoid(dBz2, r)  # Bz(edge)=B00
    Bz = np.sqrt(Bz2)
Bt = r * Bz / (R0c * qprof)
cs = lambda y: CubicSpline(r, y)
Bzr = cs(Bz)(r, 1)
rBtr = cs(r * Bt)(r, 1)
fb = MU0 * pr + Bz * Bzr + Bt * rBtr / r
q = qprof
iota = 1 / q
psit = cumulative_trapezoid(Bz * r, r, initial=0)
drdpt = 1 / (Bz * r)
d_dpt = lambda y: cs(y)(r, 1) * drdpt
B2 = Bz ** 2 + Bt ** 2
muJB = -Bt * Bzr + Bz * rBtr / r
area = 4 * np.pi ** 2 * r * R0c          # Int dS over the surface (period 2 pi R0)
gt = r * Bz
A1 = area * B2 / gt ** 3
A2 = area * muJB / gt ** 3
A3 = area * muJB ** 2 / (B2 * gt ** 3)
A4 = area / (B2 * gt)
I = r * Bt
Vt = 4 * np.pi ** 2 * R0c / Bz           # dV/dpsi_t
it_t, p_t, I_t, Vtt = d_dpt(iota), pr * drdpt, d_dpt(I), d_dpt(Vt)
tp = 2 * np.pi
Dsh = it_t ** 2 / (16 * np.pi ** 2)
Dcu = -it_t * (A2 - I_t * A1) / tp ** 4
Dwe = MU0 * p_t * (Vtt - MU0 * p_t * A4) * A1 / tp ** 6
Dge = (A2 ** 2 - A1 * A3) / tp ** 6
DM = (Dsh + Dcu + Dwe + Dge) / (4 * Dsh)
qr = cs(q)(r, 1)
DS = 0.25 + 2 * MU0 * pr * q ** 2 / (r * Bz ** 2 * qr ** 2)
m = (r > 0.1) & (r < 0.95)
val["cylinder_suydam"] = dict(force_balance_residual_rel=float(np.abs(fb[m]).max() / np.abs(MU0 * pr[m]).max()),
                              max_abs_diff_DM_minus_DSuydam=float(np.abs(DM[m] - DS[m]).max()),
                              DS_range=[float(DS[m].min()), float(DS[m].max())],
                              sample_r=[0.3, 0.6, 0.9],
                              sample_DM=[float(np.interp(z, r, DM)) for z in (0.3, 0.6, 0.9)],
                              sample_DSuydam=[float(np.interp(z, r, DS)) for z in (0.3, 0.6, 0.9)],
                              D_geod_max_abs=float(np.abs(Dge[m]).max() / Dsh[m].max()))
print("cyl", val["cylinder_suydam"], flush=True)

# ---------------- (c2) large aspect ratio circular torus ----------------
t0 = time.time()
R0t, at, B0t = 30.0, 1.0, 5.0
prof = PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1))
res = {}
for Ip, bp in ((0.35e6, 0.3),):
    b = MillerBoundary(R0t, at, 1.0, 0.0)
    eq = solve_equilibrium(b, 129, Ip, bp, B0t, prof, R0=R0t, a=at)
    v = ml.from_solver(eq, prof)
    x = np.linspace(0.04, 0.96, 93)
    P = ml.profiles(v, x, ntheta=256, R0=R0t, B0=B0t)
    # hand formula with local field: B ~ F/R_axis
    sel = (x >= 0.15) & (x <= 0.9)
    d = np.abs(P["DM"][sel] - P["D_mercier_circ"][sel])
    res = dict(R0=R0t, a=at, B0=B0t, Ip=Ip, betap=bp, q_axis=float(P["q"][0]), q_edge=float(P["q"][-1]),
               max_abs_diff_DM_code_minus_hand=float(d.max()),
               median_abs_diff=float(np.median(d)),
               sample_psiN=[0.25, 0.5, 0.75],
               sample_DM_code=[float(np.interp(z, x, P["DM"])) for z in (0.25, 0.5, 0.75)],
               sample_DM_hand_1mq2=[float(np.interp(z, x, P["D_mercier_circ"])) for z in (0.25, 0.5, 0.75)],
               sample_DM_suydam_no_toroidal=[float(np.interp(z, x, P["D_suydam"])) for z in (0.25, 0.5, 0.75)],
               seconds=time.time() - t0)
val["large_aspect_ratio_torus"] = res
print("torus", res, flush=True)
json.dump(val, open(os.path.join(OUT, "validation.json"), "w"), indent=1)
