"""map_m2_current.py : regenerate the Module 2 delta=+0.33 equilibrium (Module 2 solver) and
compute the enclosed toroidal current I(psiN) and area A(psiN). Gives the area-equivalent
radius rho(psiN) and the normalized current shape I(rho)/Ip used by mapping B."""
from pathlib import Path as _PortfolioPath
import sys, os, json, time
import numpy as np
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/src'))
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium
from matplotlib.path import Path
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
R0, A, B0, IP, KAPPA, BETAP = 6.2, 2.0, 5.3, 15.0e6, 1.7, 0.65
t0 = time.time()
b = MillerBoundary(R0, A, KAPPA, 0.33)
eq = solve_equilibrium(b, 257, IP, BETAP, B0, PolyProfiles(PolyProfiles.power(1, 1), PolyProfiles.power(2, 1)), R0=R0, a=A)
Rb, Zb = b.curve(2048)
Rf = np.linspace(Rb.min() - .01, Rb.max() + .01, 1400); Zf = np.linspace(Zb.min() - .01, Zb.max() + .01, 2000)
RR, ZZ = np.meshgrid(Rf, Zf, indexing="ij")
ins = Path(np.c_[Rb, Zb]).contains_points(np.c_[RR.ravel(), ZZ.ravel()]).reshape(RR.shape)
x = np.clip(eq.psiN(RR[ins], ZZ[ins]), 0, 1); Rin = RR[ins]
dA = (Rf[1] - Rf[0]) * (Zf[1] - Zf[0])
Jphi = eq.J_func(Rin, x)
xs = np.linspace(0, 1, 201)
order = np.argsort(x); xo = x[order]
cA = np.cumsum(np.full(xo.size, dA)); cI = np.cumsum(Jphi[order] * dA)
idx = np.searchsorted(xo, xs, side="right")
Aenc = np.where(idx > 0, cA[np.maximum(idx - 1, 0)], 0.0); Ienc = np.where(idx > 0, cI[np.maximum(idx - 1, 0)], 0.0)
Aenc[-1], Ienc[-1] = cA[-1], cI[-1]
res = dict(psiN=xs.tolist(), rho=np.sqrt(Aenc / Aenc[-1]).tolist(), I_over_Ip=(Ienc / Ienc[-1]).tolist(),
           Ip_sum_A=float(Ienc[-1]), area_m2=float(Aenc[-1]), seconds=time.time() - t0)
json.dump(res, open(os.path.join(OUT, "m2_current_rho.json"), "w"), indent=1)
print(res["Ip_sum_A"], res["area_m2"], res["seconds"])
for i in range(0, 201, 20): print(xs[i], round(res["rho"][i], 4), round(res["I_over_Ip"][i], 4))
