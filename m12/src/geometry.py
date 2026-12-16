"""Flux-surface geometry for the 1D transport model, built from the saved
TokaMaker equilibrium of design v32 (Module 10 export).

Radial coordinate: rho = sqrt(V(psi)/V_total)  (volume-based minor radius).
Quantities returned on a rho grid:
  Vp(rho)  = dV/drho                        [m^3]
  G(rho)   = dV/drho * <|grad rho|^2>       [m]     (transport metric)
  Ap(rho)  = dA/drho  (poloidal cross-section area) [m^2]
Method: co-area formula on the (R,Z) grid. For s = psiN,
  K(s) = integral over {psiN < s} of |grad s|^2 dV, and dK/ds = surface integral of |grad s| dS,
so  G = (drho/ds) * dK/ds.
"""
from pathlib import Path as _PortfolioPath
import numpy as np
from matplotlib.path import Path

EQ = str(_PortfolioPath(__file__).resolve().parents[2] / 'm10/tm_run/sparc_v32_tokamaker.npz')


def build(nrho=201, eq_file=EQ, nbins=120):
    d = np.load(eq_file)
    R, Z, psi = d["R"], d["Z"], d["psi_tokamaker"]
    pl, pa = float(d["psi_lcfs_tm"]), float(d["psi_axis_tm"])
    s = (psi - pa) / (pl - pa)                      # psiN: 0 axis, 1 LCFS
    RR, ZZ = np.meshgrid(R, Z, indexing="ij")
    dR, dZ = R[1] - R[0], Z[1] - Z[0]
    inside = Path(np.c_[d["Rb"], d["Zb"]]).contains_points(
        np.c_[RR.ravel(), ZZ.ravel()]).reshape(RR.shape) & (s <= 1.0)
    gR, gZ = np.gradient(s, dR, dZ)
    g2 = gR**2 + gZ**2
    dA = dR * dZ * np.ones_like(RR)
    dV = 2 * np.pi * RR * dA
    sv, Av, Vv, Kv = s[inside], dA[inside], dV[inside], (g2 * dV)[inside]
    edges = np.linspace(0, 1, nbins + 1)
    idx = np.clip(np.digitize(sv, edges) - 1, 0, nbins - 1)
    Vc = np.r_[0, np.cumsum(np.bincount(idx, Vv, nbins))]
    Ac = np.r_[0, np.cumsum(np.bincount(idx, Av, nbins))]
    Kc = np.r_[0, np.cumsum(np.bincount(idx, Kv, nbins))]
    Vtot, Atot = Vc[-1], Ac[-1]
    rho_e = np.sqrt(Vc / Vtot)
    # |grad rho|^2 = (drho/ds)^2 |grad s|^2 on a surface, so
    # G = d/drho [integral of |grad rho|^2 dV] = (dK/drho) (drho/ds)^2 = dK drho / ds^2 per bin
    dK = np.diff(Kc); drho = np.diff(rho_e); dAb = np.diff(Ac); ds = np.diff(edges)
    rc = 0.5 * (rho_e[1:] + rho_e[:-1])
    ok = drho > 0
    Gc = dK[ok] * drho[ok] / ds[ok]**2   # = G(rho)
    Apc = dAb[ok] / drho[ok]        # = dA/drho
    rc = rc[ok]
    # smooth fits: G/rho and Ap/rho as polynomials in rho^2 (regular at the axis)
    pG = np.polyfit(rc**2, Gc / rc, 4)
    pA = np.polyfit(rc**2, Apc / rc, 4)
    rho = np.linspace(0, 1, nrho)
    G = rho * np.polyval(pG, rho**2)
    Ap = rho * np.polyval(pA, rho**2)
    Ap *= Atot / np.trapezoid(Ap, rho)               # keep total area exact
    Vp = 2 * Vtot * rho
    # midplane chord through the magnetic axis for line-averaged density
    jz = np.argmin(abs(Z - float(d["Z_axis"])))
    chord = inside[:, jz]
    rho_chord = np.sqrt(np.interp(np.clip(s[chord, jz], 0, 1), edges, Vc) / Vtot)
    a = float(d["a_geo"]); R0 = float(d["R_geo"])
    kappa_a = Atot / (np.pi * a**2)
    geo = dict(rho=rho, Vp=Vp, G=G, Ap=Ap, Vtot=Vtot, Atot=Atot, a=a, R0=R0,
               kappa=float(d["kappa"]), delta=float(d["delta"]), kappa_a=kappa_a,
               B0=float(d["B0"]), Ip=float(d["Ip"]), rho_chord=np.sort(rho_chord),
               chord_len=chord.sum() * dR, raw=dict(rc=rc, Gc=Gc, Apc=Apc))
    return geo


if __name__ == "__main__":
    g = build()
    print("Vtot", g["Vtot"], "Atot", g["Atot"], "kappa_a", g["kappa_a"], "a", g["a"], "R0", g["R0"])
    # ellipse estimate for comparison: G ~ 2 V rho (1+k^2)/(2 k^2 a^2)
    k = g["kappa"]
    print("G(1)", g["G"][-1], "ellipse est", 2 * g["Vtot"] * (1 + k**2) / (2 * k**2 * g["a"]**2))
    print("fit resid G", np.max(abs(np.interp(g["raw"]["rc"], g["rho"], g["G"]) / g["raw"]["Gc"] - 1)))
    print("chord len", g["chord_len"])
