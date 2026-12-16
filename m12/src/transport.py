"""1D (radial) steady-state two-fluid power balance for tokamak design v32.

Equations (steady state, flux-surface averaged, rho = sqrt(V/V_tot)):
   d/drho [ G n_s chi_s dT_s/drho ] = - V'(rho) S_s(rho),   s = e, i
   G = V' <|grad rho|^2>   (from the TokaMaker equilibrium, geometry.py)
Integrating once:  q_s(rho) = -G n_s chi_s dT_s/drho = P_s(rho) = int_0^rho V' S_s drho'
and T_s(rho) = T_edge + int_rho^1 P_s / (G n_s chi_s) drho'.
Sources S_e = f_e,alpha p_alpha + f_e,aux p_aux + p_ohm - p_rad - p_ei
        S_i = f_i,alpha p_alpha + f_i,aux p_aux + p_ei
The global level chi_0 of the diffusivity is iterated so that
   tau_E = W / P_loss = H98 * tau_98(P_loss),   P_loss = P_alpha + P_aux + P_ohm - P_rad
(definition of P_loss as in Creely et al. 2020 eq. 4.1 text: radiation excluded).

Published formulas used (see writeup for full references):
  D-T reactivity: Bosch & Hale (1992) Nucl. Fusion 32, 611, Table VII parameters.
  Bremsstrahlung: NRL Plasma Formulary (Huba 2019), P = 5.34e-37 Zeff ne^2 sqrt(Te[keV]) W/m^3.
  e-i exchange: Wesson, Tokamaks (2011) sec. 2.14: tau_e = 1.09e16 Te[keV]^1.5/(n_e lnL),
                Q_ei = 3 m_e n_e (Te-Ti)/tau_e * sum_j n_j Z_j^2/(n_e m_j).
  Alpha energy split: Stix (1972) Plasma Phys. 14, 367, critical energy E_c.
  Spitzer resistivity: Wesson (2011) sec. 2.16, eta = 1.65e-9 Zeff lnL / Te[keV]^1.5 Ohm m.
  Confinement: ITER Physics Basis (1999) IPB98(y,2), as quoted in Creely et al. (2020) eq. 4.1.
  Greenwald density: Greenwald (2002) PPCF 44, R27: n_G[1e20] = Ip[MA]/(pi a^2).
"""
import numpy as np

keV = 1.602176634e-16          # J
MU0 = 4e-7 * np.pi
ME = 9.1093837e-31
AMU = 1.66053907e-27
E_ALPHA = 3.52e3 * keV         # J (Bosch-Hale Q-value split, 17.6 MeV total)
E_FUS = 17.6e3 * keV
C_BR = 5.34e-37                # W m^3 keV^-1/2 (NRL formulary, as in the portfolio Lawson calculator)


def sigv_BH(T):
    """D-T <sigma v> [m^3/s], Bosch & Hale (1992); T in keV (valid 0.2-100 keV)."""
    T = np.maximum(np.asarray(T, float), 0.2)
    BG, mrc2 = 34.3827, 1124656.0
    C1, C2, C3, C4, C5, C6, C7 = 1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3, 1.35e-2, -1.0675e-4, 1.366e-5
    th = T / (1 - T * (C2 + T * (C4 + T * C6)) / (1 + T * (C3 + T * (C5 + T * C7))))
    xi = np.cbrt(BG**2 / (4 * th))
    return C1 * th * np.sqrt(xi / (mrc2 * T**3)) * np.exp(-3 * xi) * 1e-6


def alpha_ion_fraction(Te, zsum):
    """Fraction of 3.52 MeV alpha energy given to ions during slowing down (Stix 1972).
    E_c = 14.8 A_alpha Te [sum_j n_j Z_j^2/(n_e A_j)]^(2/3);  f_i = (1/y) int_0^y du/(1+u^1.5), y=E_alpha/E_c."""
    Ec = 14.8 * 4.0 * np.asarray(Te) * zsum ** (2 / 3)
    y = 3520.0 / Ec
    u = np.linspace(0, 1, 401)[None, :] * np.atleast_1d(y)[:, None]
    f = np.trapezoid(1 / (1 + u**1.5), u, axis=1) / np.atleast_1d(y)
    return f.reshape(np.shape(Te))


def tau98(H, Ip_MA, B0, nbar19, Ploss_MW, R0, kappa_a, eps, M=2.5):
    """IPB98(y,2) (ITER Physics Basis 1999; Creely et al. 2020 eq. 4.1)."""
    return (0.0562 * H * Ip_MA**0.93 * B0**0.15 * nbar19**0.41 * Ploss_MW**-0.69
            * R0**1.97 * kappa_a**0.78 * eps**0.58 * M**0.19)


DEFAULTS = dict(
    H98=1.0, Paux=25e6, fG=0.37,                 # fG on line-averaged density
    f_DT=0.85, f_He=0.06, Z_imp=8.0, A_imp=16.0,  # Creely 2020: dilution 0.85, 6% He, lumped Z=8
    Zeff=1.5, rad_mult=2.25,                     # Creely 2020: Zeff 1.5; P_rad ~ 2.25 x P_brems
    n_edge_frac=0.3, alpha_n=0.754,              # gives nu_ne = n0/<n> = 1.43 (= Creely nu_ni + 0.1)
    T_edge=0.2,                                  # keV at rho = 1 (assumption)
    chi_core_c=3.0,                              # chi ~ (1 + c rho^2) in the core
    ped_rho=0.93, ped_w=0.015, ped_factor=0.15,  # edge transport barrier: chi reduced to 15%
    chi_i_over_e=1.0,
    aux_w=0.25, aux_fe=0.5,                      # ICRF: Gaussian on axis, half to electrons
    lnL=17.0, ohmic=True, alpha=True, brems=True, exchange=True,
    flat_density=False, const_chi=False, chi_fixed=None, uniform_aux=False,
    match_H98=True, M=2.5,
)


def density_profile(rho, geo, p):
    a, Ip = geo["a"], geo["Ip"]
    nG = Ip / 1e6 / (np.pi * a**2) * 1e20
    if p["flat_density"]:
        shape = np.ones_like(rho)
    else:
        shape = p["n_edge_frac"] + (1 - p["n_edge_frac"]) * (1 - rho**2) ** p["alpha_n"]
    # line average along the midplane chord through the axis
    rc = geo["rho_chord"]
    if p["flat_density"]:
        line = 1.0
    else:
        line = np.mean(p["n_edge_frac"] + (1 - p["n_edge_frac"]) * (1 - rc**2) ** p["alpha_n"])
    n0 = p["fG"] * nG / line
    return n0 * shape, nG


def chi_shape(rho, p):
    if p["const_chi"]:
        return np.ones_like(rho)
    s = 1 + p["chi_core_c"] * rho**2
    step = 0.5 * (1 + np.tanh((rho - p["ped_rho"]) / p["ped_w"]))
    return s * (1 - (1 - p["ped_factor"]) * step)


def cumint(y, x):
    out = np.zeros_like(y)
    out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))
    return out


def solve(geo, **kw):
    p = dict(DEFAULTS); p.update(kw)
    rho, Vp, G = geo["rho"], geo["Vp"], geo["G"]
    Gs = np.maximum(G, 1e-12)
    ne, nG = density_profile(rho, geo, p)
    nDT = p["f_DT"] * ne; nHe = p["f_He"] * ne
    nimp = max(0.0, (1 - p["f_DT"] - 2 * p["f_He"]) / p["Z_imp"]) * ne
    ni_tot = nDT + nHe + nimp
    zsum = p["f_DT"] * (0.5 / 2 + 0.5 / 3) + p["f_He"] * 4 / 4 + (nimp[0] / ne[0]) * p["Z_imp"]**2 / p["A_imp"]
    xshape = chi_shape(rho, p)
    # auxiliary deposition profile (W/m^3 per W)
    if p["uniform_aux"]:
        dep = np.ones_like(rho)
    else:
        dep = np.exp(-(rho / p["aux_w"])**2)
    dep = dep / np.trapezoid(dep * Vp, rho)
    paux = p["Paux"] * dep
    Te = p["T_edge"] + 10 * (1 - rho**2); Ti = Te.copy()
    chi0 = p["chi_fixed"] if p["chi_fixed"] is not None else 0.5
    Vtot = geo["Vtot"]; a, R0 = geo["a"], geo["R0"]
    rc = geo["rho_chord"]
    nbar = np.mean(np.interp(rc, rho, ne))
    hist = []
    N = len(rho) - 1                       # node N (rho = 1) is the Dirichlet boundary
    h = rho[1] - rho[0]
    rf = 0.5 * (rho[1:] + rho[:-1])        # faces j+1/2, j = 0..N-1
    Gf = np.interp(rf, rho, G)
    if "G_func" in geo:
        Gf = geo["G_func"](rf)
    nef = np.interp(rf, rho, ne); nif = np.interp(rf, rho, ni_tot)
    xf = chi_shape(rf, p)
    Vf = Vtot * rf**2
    dV = np.empty(N); dV[0] = Vf[0]; dV[1:] = Vf[1:] - Vf[:-1]   # control volumes of nodes 0..N-1
    from scipy.sparse import diags, bmat
    from scipy.sparse.linalg import spsolve

    def lin_solve(chi0, Se_ex, Si_ex, kei):
        """Solve the FV system with explicit sources Se_ex, Si_ex (W/m^3, nodes 0..N-1)
        and implicit exchange kei*(Te-Ti) (W/m^3/keV)."""
        out = []
        mats = []
        for nf, ratio in ((nef, 1.0), (nif, p["chi_i_over_e"])):
            D = Gf * nf * chi0 * ratio * xf * keV / h          # W/keV per face
            main = np.zeros(N); lo = np.zeros(N - 1); up = np.zeros(N - 1)
            main += D                                          # outer face j+1/2
            main[1:] += D[:-1]                                 # inner face j-1/2
            up[:] = -D[:-1]; lo[:] = -D[:-1]
            rhs_b = np.zeros(N); rhs_b[-1] = D[-1] * p["T_edge"]
            mats.append((diags([lo, main, up], [-1, 0, 1]), rhs_b))
        K = diags(kei * dV)
        A = bmat([[mats[0][0] + K, -K], [-K, mats[1][0] + K]]).tocsc()
        b = np.r_[Se_ex * dV + mats[0][1], Si_ex * dV + mats[1][1]]
        x = spsolve(A, b)
        return np.r_[x[:N], p["T_edge"]], np.r_[x[N:], p["T_edge"]]

    for it in range(400):
        sv = sigv_BH(Ti)
        pfus = (nDT / 2) ** 2 * sv * E_FUS if p["alpha"] else 0 * rho
        palpha = pfus * E_ALPHA / E_FUS
        fi_a = alpha_ion_fraction(Te, zsum) if p["alpha"] else 0 * rho
        pbr = C_BR * p["Zeff"] * ne**2 * np.sqrt(np.maximum(Te, 1e-3)) if p["brems"] else 0 * rho
        prad = p["rad_mult"] * pbr
        if p["exchange"]:
            tau_e = 1.09e16 * np.maximum(Te, 1e-3)**1.5 / (ne * p["lnL"])
            kei = 3 * ME / AMU * ne * keV / tau_e * zsum
        else:
            kei = 0 * rho
        if p["ohmic"]:
            eta = 1.65e-9 * p["Zeff"] * p["lnL"] / np.maximum(Te, 1e-2)**1.5
            sig = 1 / eta
            E = geo["Ip"] / np.trapezoid(sig * geo["Ap"], rho)
            poh = sig * E**2
        else:
            poh = 0 * rho
        Se = (1 - fi_a) * palpha + p["aux_fe"] * paux + poh - prad
        Si = fi_a * palpha + (1 - p["aux_fe"]) * paux
        Te_new, Ti_new = lin_solve(chi0, Se[:N], Si[:N], kei[:N])
        Te_new = np.maximum(Te_new, 0.05); Ti_new = np.maximum(Ti_new, 0.05)
        W = 1.5 * np.trapezoid((ne * Te_new + ni_tot * Ti_new) * keV * Vp, rho)
        Pin = np.trapezoid((palpha + paux + poh) * Vp, rho)
        Ploss = Pin - np.trapezoid(prad * Vp, rho)
        chi_ok = True
        if p["match_H98"] and p["chi_fixed"] is None:
            t98 = tau98(p["H98"], geo["Ip"] / 1e6, geo["B0"], nbar / 1e19, max(Ploss, 1e5) / 1e6, R0,
                        geo["kappa_a"], a / R0, p["M"])
            ratio = W / (t98 * max(Ploss, 1e5))
            chi0 *= np.clip(ratio, 0.7, 1.4) ** 0.7
            chi_ok = abs(ratio - 1) < 1e-8
        dT = max(np.max(abs(Te_new - Te) / Te_new), np.max(abs(Ti_new - Ti) / Ti_new))
        w = 0.6
        Te = (1 - w) * Te + w * Te_new; Ti = (1 - w) * Ti + w * Ti_new
        hist.append(dT)
        if dT < 1e-10 and chi_ok and it > 5:
            break
    pei = kei * (Te - Ti)
    # final consistent diagnostics with converged profiles
    sv = sigv_BH(Ti)
    pfus = (nDT / 2) ** 2 * sv * E_FUS if p["alpha"] else 0 * rho
    palpha = pfus * E_ALPHA / E_FUS
    Pfus = np.trapezoid(pfus * Vp, rho); Palpha = Pfus * E_ALPHA / E_FUS
    Paux_in = np.trapezoid(paux * Vp, rho)
    Poh = np.trapezoid(poh * Vp, rho)
    Pbr = np.trapezoid(pbr * Vp, rho); Prad = p["rad_mult"] * Pbr
    Pei = np.trapezoid(pei * Vp, rho)
    W = 1.5 * np.trapezoid((ne * Te + ni_tot * Ti) * keV * Vp, rho)
    Ploss = Palpha + Paux_in + Poh - Prad
    # independent edge flux from the converged temperature gradient (2nd-order one-sided)
    q_edge = -(Gf[-1] * nef[-1] * chi0 * xf[-1] * (Te[-1] - Te[-2]) / h
               + Gf[-1] * nif[-1] * p["chi_i_over_e"] * chi0 * xf[-1] * (Ti[-1] - Ti[-2]) / h) * keV
    vavg = lambda f: np.trapezoid(f * Vp, rho) / Vtot
    pavg = vavg((ne * Te + ni_tot * Ti) * keV)
    beta_t = 2 * MU0 * pavg / geo["B0"]**2
    beta_N = beta_t * 100 * a * geo["B0"] / (geo["Ip"] / 1e6)
    tauE = W / Ploss if Ploss > 0 else np.nan
    t98 = tau98(1.0, geo["Ip"] / 1e6, geo["B0"], nbar / 1e19, Ploss / 1e6, R0, geo["kappa_a"], a / R0, p["M"])
    res = dict(
        params={k: v for k, v in p.items() if not isinstance(v, np.ndarray)},
        Q=Pfus / Paux_in if Paux_in > 0 else np.inf,
        Q_in=Pfus / (Paux_in + Poh) if (Paux_in + Poh) > 0 else np.inf,
        Pfus_MW=Pfus / 1e6, Palpha_MW=Palpha / 1e6, Paux_MW=Paux_in / 1e6, Pohm_MW=Poh / 1e6,
        Pbrem_MW=Pbr / 1e6, Prad_MW=Prad / 1e6, Pei_MW=Pei / 1e6, Ploss_MW=Ploss / 1e6,
        Pedge_flux_MW=q_edge / 1e6, W_MJ=W / 1e6, tauE_s=tauE, tau98_H1_s=t98, H98_achieved=tauE / t98,
        chi0=chi0, chi_e_mid=chi0 * np.interp(0.5, rho, xshape),
        ne0=ne[0], ne_avg=vavg(ne), nbar=nbar, nG=nG, fG_line=nbar / nG,
        Te0=Te[0], Ti0=Ti[0], Te_avg=vavg(Te), Ti_avg=vavg(Ti),
        Te_nw=vavg(ne * Te) / vavg(ne), Ti_nw=vavg(ni_tot * Ti) / vavg(ni_tot),
        nu_T=Te[0] / vavg(Te), nu_ne=ne[0] / vavg(ne),
        beta_t=beta_t, beta_N=beta_N, Pfus_density=Pfus / 1e6 / Vtot,
        iters=it + 1, final_dT=hist[-1],
        balance_err=(Palpha + Paux_in + Poh - Prad - q_edge) / (Palpha + Paux_in + Poh),
        fi_alpha_avg=np.trapezoid(palpha * alpha_ion_fraction(Te, zsum) * Vp, rho) / max(Palpha, 1e-30) if p["alpha"] else 0,
    )
    prof = dict(rho=rho, ne=ne, ni=ni_tot, nDT=nDT, Te=Te, Ti=Ti, chie=chi0 * xshape,
                palpha=palpha, paux=paux, poh=poh, prad=p["rad_mult"] * (C_BR * p["Zeff"] * ne**2 * np.sqrt(Te)) if p["brems"] else 0 * rho,
                pei=pei)
    return res, prof
