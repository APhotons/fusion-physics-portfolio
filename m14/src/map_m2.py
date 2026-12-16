"""map_m2.py : map the Module 2 (delta=+0.33) q(psiN) to a cylindrical q(rho), rho = sqrt(A/A_edge)
(area-equivalent minor radius), using the saved Module 2 equilibrium arrays."""
from pathlib import Path as _PortfolioPath
import numpy as np, json, os
from scipy.interpolate import RegularGridInterpolator
from matplotlib.path import Path
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(os.path.dirname(HERE), "out")
d = np.load(str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/out/eq_pos.npz'))
R, Z, psi = d["R"], d["Z"], d["psi"]
it = RegularGridInterpolator((R, Z), psi)
psib = float(np.mean(it(np.c_[d["Rb"], d["Zb"]])))
psia = float(d["psi_axis"])
# refine grid 4x for area counting
Rf = np.linspace(d["Rb"].min() - .02, d["Rb"].max() + .02, 1200)
Zf = np.linspace(d["Zb"].min() - .02, d["Zb"].max() + .02, 1800)
RR, ZZ = np.meshgrid(Rf, Zf, indexing="ij")
inside = Path(np.c_[d["Rb"], d["Zb"]]).contains_points(np.c_[RR.ravel(), ZZ.ravel()]).reshape(RR.shape)
pN = (psia - it(np.c_[RR.ravel(), ZZ.ravel()]).reshape(RR.shape)) / (psia - psib)
dA = (Rf[1] - Rf[0]) * (Zf[1] - Zf[0])
Atot = inside.sum() * dA
xs = np.r_[0.0, d["xq"]]
area = np.array([((pN <= x) & inside).sum() * dA for x in xs])
area[-1] = Atot
rho = np.sqrt(area / Atot)
q = np.r_[float(d["q0"]), d["q"]]
res = dict(psi_axis=psia, psi_boundary=psib, area_m2=Atot, a_eff_m=float(np.sqrt(Atot / np.pi)),
           psiN=xs.tolist(), rho=rho.tolist(), q=q.tolist(), q0=float(d["q0"]), q95=float(d["q95"]),
           R0=float(d["R0"]), a=float(d["a"]), B0=float(d["B0"]), Ip=float(d["Ip"]), kappa=float(d["kappa"]))
json.dump(res, open(os.path.join(OUT, "m2_q_rho.json"), "w"), indent=1)
print(res["psi_axis"], psib, Atot, res["a_eff_m"])
for a, b, c in zip(xs[::6], rho[::6], q[::6]): print(round(a, 3), round(b, 4), round(c, 3))
