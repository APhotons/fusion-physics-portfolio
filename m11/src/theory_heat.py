"""Maxwellian averages of the Module 11 monoenergetic (pitch-angle only) asymptotes,
used as a reference for the pitch-only Maxwellian runs and to compare the banana
coefficient of a test-particle model with the Chang-Hinton / Hinton-Hazeltine 0.66.

For a monoenergetic diffusivity D(x), a Maxwellian test-particle population gives
  D_avg   = <D(x)>
  chi     = L_hh = <(x^2 - 5/2)^2 D(x)>      (heat flux q = -n chi dT/dr at p' = 0)
with <.> the Maxwellian speed average (weight (4/sqrt(pi)) x^2 exp(-x^2)).
"""
import numpy as np
from scipy.integrate import quad
import heat as h
import theory


def maxw_avg(f):
    return quad(lambda x: f(x) * 4 / np.sqrt(np.pi) * x * x * np.exp(-x * x), 0, 8, limit=400)[0]


def pitch_only_refs(nustar, tok, r0, vT):
    eps = r0 / tok.R0; q = float(tok.q_of_r(r0))
    Om0 = h.c.QC * tok.B0 / h.c.M
    rhoT = vT / Om0
    ft = theory.trapped_fraction(tok, r0)
    nuhat = h.nuhat_from_nustar(nustar, tok, r0, vT)
    nuD = lambda x: float(h.rates(x, nuhat)[0])
    Db = lambda x: ft * nuD(x) * q * q * (x * rhoT) ** 2 / (3 * eps ** 2)
    Dp = lambda x: np.pi * q * x * vT * (x * rhoT) ** 2 / (16 * tok.R0)
    Dps = lambda x: 2.0 / 3.0 * nuD(x) * q * q * (x * rhoT) ** 2
    w = lambda x: (x * x - 2.5) ** 2
    out = {}
    for name, D in (("banana", Db), ("plateau", Dp), ("PS", Dps)):
        out[f"D_{name}"] = maxw_avg(D)
        out[f"chi_{name}"] = maxw_avg(lambda x: w(x) * D(x))
    return out


if __name__ == "__main__":
    import collide as c, orbits as ob, json
    tok = c.TOK; vT = np.sqrt(2 * 0.01 * ob.KEV / c.M)
    eps = 0.25 / 1.7; q = 1.5
    # banana coefficient comparison in units of sqrt(eps) rho_theta^2 / tau_i
    ns = 0.01
    ref = pitch_only_refs(ns, tok, 0.25, vT)
    chi_ch, info = h.chang_hinton_chi(ns, tok, 0.25, vT)
    unit = np.sqrt(eps) * info["rho_theta"] ** 2 * info["inv_tau_i"]
    print(json.dumps(dict(test_particle_banana_coef=ref["chi_banana"] / unit,
                          CH_banana_coef_with_geometry=chi_ch / unit, HH_leading=0.66,
                          f1=info["f1"], f2=info["f2"]), indent=1))
