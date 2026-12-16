"""beam.py : pencil-beam attenuation along a tangential midplane chord in the Module 2
ITER-like equilibrium (delta = +0.33), and birth markers for the orbit code.

Geometry (assumed): the chord lies in the plane Z = Z_axis, at x = R_tan, running in +y, so the
toroidal velocity component is v R_tan / R. Direction is chosen co-current from the sign of the
equilibrium's poloidal field. R_tan = 5.3 m (assumption; a near-axis tangency like ITER's heating
beams, value not taken from an ITER document).
"""
from pathlib import Path as _PortfolioPath
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/src'))
from field import ShapedField
from orbits import guiding_center_from_fo
from nbi import ne_of, Te_of, sigma_stop, attenuate, M_D, E_CH, KEV, PROF

OUT = os.path.join(os.path.dirname(HERE), "out")
R_TAN = 5.3
ENERGIES_KEV = [100.0, 500.0, 1000.0]
A_BEAM = 2.0


def chord(f, ds=1e-3, direction=1.0):
    Rmax = f.Rb.max() + 0.1
    Y = np.sqrt(Rmax ** 2 - R_TAN ** 2)
    BZ_out = f.B_cyl(np.array([f.R_axis + 1.0]), np.array([f.Z_axis]))[2][0]
    ip_sign = -np.sign(BZ_out) * direction  # Ip along +phi gives B_Z < 0 outboard; direction=-1: counter-current
    y = np.arange(-Y, Y + ds, ds) * ip_sign   # travel direction: +y for co-current if ip_sign>0
    s = np.abs(y - y[0])
    x = np.full_like(y, R_TAN)
    R = np.hypot(x, y)
    Z = np.full_like(y, f.Z_axis)
    psiN = f.psiN(R, Z)
    psiN = np.where(np.isfinite(psiN), psiN, 2.0)
    # outside the LCFS region along the chord psiN>1 (vacuum); also guard the private region
    return dict(s=s, x=x, y=y, R=R, Z=Z, psiN=psiN, ip_sign=float(ip_sign),
                vdir=np.array([0.0, ip_sign, 0.0]))


def run(nmark=1200, direction=1.0, suffix="", energies=ENERGIES_KEV):
    f = ShapedField(os.path.join(OUT, "eq_pos.npz"))
    c = chord(f, direction=direction)
    ne, Te = ne_of(c["psiN"]), Te_of(c["psiN"])
    res = dict(R_tan_m=R_TAN, profiles=PROF, ip_sign=c["ip_sign"], chord_length_m=float(c["s"][-1]),
               path_in_plasma_m=float(np.sum(c["psiN"] < 1) * (c["s"][1] - c["s"][0])), beams={})
    prof = dict(s=c["s"], psiN=c["psiN"], R=c["R"])
    bins = np.linspace(0, 1, 41)
    for Eb in energies:
        sig = sigma_stop(Eb / A_BEAM, ne, Te)
        I, dep = attenuate(c["s"], ne, sig)
        shine = float(I[-1])
        # deposition vs psiN: fraction of injected neutrals ionized per psiN bin
        w = dep * (c["s"][1] - c["s"][0])
        h, _ = np.histogram(c["psiN"], bins=bins, weights=w)
        line_int = float(np.trapezoid(ne, c["s"]))
        # birth markers: equal-weight quantiles of the deposited fraction
        F = 1 - I
        u = (np.arange(nmark) + 0.5) / nmark * F[-1]
        sb = np.interp(u, F, c["s"])
        xb = np.stack([np.full(nmark, R_TAN), np.interp(sb, c["s"], c["y"]), np.full(nmark, f.Z_axis)], -1)
        v = np.sqrt(2 * Eb * KEV / M_D)
        vb = np.tile(c["vdir"] * v, (nmark, 1))
        gc = guiding_center_from_fo(f, xb, vb, M_D, E_CH)
        Rg, Zg = np.hypot(gc[:, 0], gc[:, 1]), gc[:, 2]
        phig = np.arctan2(gc[:, 1], gc[:, 0])
        BR, BP, BZ = f.B_cyl(Rg, Zg)
        B = np.sqrt(BR ** 2 + BP ** 2 + BZ ** 2)
        c_, s_ = np.cos(phig), np.sin(phig)
        bx, by = (BR * c_ - BP * s_) / B, (BR * s_ + BP * c_) / B
        bz = BZ / B
        vpar = vb[:, 0] * bx + vb[:, 1] * by + vb[:, 2] * bz
        mu = M_D * (v ** 2 - vpar ** 2) / (2 * B)
        np.savez(os.path.join(OUT, f"birth_{int(Eb)}keV{suffix}.npz"), R=Rg, phi=phig, Z=Zg, vpar=vpar, mu=mu,
                 psiN_birth=f.psiN(np.hypot(xb[:, 0], xb[:, 1]), xb[:, 2]),
                 psiN_gc=f.psiN(Rg, Zg), weight=np.full(nmark, F[-1] / nmark), E0_keV=Eb)
        prof[f"I_{int(Eb)}"] = I
        prof[f"sigma_{int(Eb)}"] = sig
        pb = f.psiN(np.hypot(xb[:, 0], xb[:, 1]), xb[:, 2])
        res["beams"][f"{int(Eb)}keV"] = dict(
            E_keV=Eb, E_per_amu_keV=Eb / A_BEAM, shine_through=shine,
            sigma_at_core_m2=float(sigma_stop(Eb / A_BEAM, PROF["n0"], PROF["Te0_keV"])),
            line_integrated_density_m2=line_int,
            mfp_at_core_m=float(1 / (PROF["n0"] * sigma_stop(Eb / A_BEAM, PROF["n0"], PROF["Te0_keV"]))),
            mean_psiN_birth=float(np.mean(pb)), median_psiN_birth=float(np.median(pb)),
            frac_birth_psiN_lt_0p3=float(np.mean(pb < 0.3)), frac_birth_psiN_gt_0p7=float(np.mean(pb > 0.7)),
            mean_pitch_vpar_over_v=float(np.mean(vpar / v)),
            dep_hist_psiN_edges=bins.tolist(), dep_frac_per_bin=h.tolist())
        print(Eb, json.dumps({k: v_ for k, v_ in res["beams"][f"{int(Eb)}keV"].items() if not isinstance(v_, list)}), flush=True)
    np.savez(os.path.join(OUT, f"chord_profiles{suffix}.npz"), **prof)
    json.dump(res, open(os.path.join(OUT, f"beam{suffix}.json"), "w"), indent=1)
    return res


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "ctr":
        run(direction=-1.0, suffix="_ctr", energies=[100.0, 1000.0])
    else:
        run()
