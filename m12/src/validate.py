"""Validation tests for the 1D transport solver.
V1: analytic steady states in a cylinder (all physics source terms off).
    (a) constant chi, uniform heating:  T = T_a + S a^2 (1 - rho^2) / (4 n chi)
    (b) chi = chi0 (1 + 3 rho^2), uniform heating:  T = T_a + S a^2 ln(4/(1+3 rho^2)) / (12 n chi0)
V2: global energy balance at the v32 operating point (in geometry from the equilibrium).
V3: consistency with the portfolio Lawson calculator (0D, ported line for line from the
    portfolio page JavaScript: Bosch-Hale <sv>, P_alpha = f^2 n^2 <sv> E_a / 4,
    P_loss = 3 n T / tau, P_br = 5.34e-37 n^2 sqrt(T), Q = 5 P_alpha / (P_loss + P_br - P_alpha)).
"""
from pathlib import Path as _PortfolioPath
import json, sys
import numpy as np
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[2] / 'm12/src'))
import transport as T
import geometry

keV = T.keV


def cylinder(nrho, a=0.6, L=2 * np.pi * 1.8, Ip=8.7e6):
    rho = np.linspace(0, 1, nrho)
    Vtot = np.pi * a**2 * L
    return dict(rho=rho, Vp=2 * Vtot * rho, G=2 * np.pi * L * rho, G_func=lambda r: 2 * np.pi * L * r,
                Ap=2 * a**2 * np.pi * rho, Vtot=Vtot, a=a, R0=L / (2 * np.pi), Ip=Ip, B0=12.2,
                kappa_a=1.0, rho_chord=np.abs(np.linspace(-1, 1, 401)))


OFF = dict(alpha=False, brems=False, exchange=False, ohmic=False, flat_density=True,
           uniform_aux=True, match_H98=False, T_edge=1.0, Paux=20e6, aux_fe=0.5)


def v1(nrho, case):
    g = cylinder(nrho)
    g["rho_chord"] = np.abs(np.linspace(-1, 1, 401))
    chi0 = 0.5
    if case == "a":
        kw = dict(const_chi=True, chi_fixed=chi0)
    else:
        kw = dict(const_chi=False, chi_fixed=chi0, chi_core_c=3.0, ped_factor=1.0)
    res, pr = T.solve(g, **OFF, **kw)
    rho = pr["rho"]; Se = 0.5 * 20e6 / g["Vtot"]; a = g["a"]
    out = {}
    for sp, n in (("e", pr["ne"]), ("i", pr["ni"])):
        if case == "a":
            Tex = 1.0 + Se * a**2 * (1 - rho**2) / (4 * n * chi0) / keV
        else:
            Tex = 1.0 + Se * a**2 * np.log(4 / (1 + 3 * rho**2)) / (12 * n * chi0) / keV
        Tnum = pr["Te"] if sp == "e" else pr["Ti"]
        out[sp] = float(np.max(np.abs(Tnum - Tex)) / np.max(Tex))
        out["T0_" + sp] = [float(Tnum[0]), float(Tex[0])]
    out["balance_err"] = res["balance_err"]
    return out


def lawson_calc(n, Tk, tau, f):
    Pa = f * f * n * n * T.sigv_BH(Tk) * T.E_ALPHA / 4
    Pl = 3 * n * Tk * keV / tau
    Pb = 5.34e-37 * n * n * np.sqrt(Tk)
    aux = Pl + Pb - Pa
    return dict(Q=np.inf if aux <= 0 else 5 * Pa / aux, Pf=5 * Pa, Pa=Pa, Pb=Pb, Pl=Pl, aux=aux)


def ntau_req(Tk, Q, f=1.0):
    g = f * f * T.sigv_BH(Tk) * T.E_ALPHA / 4 * (1 + 5 / Q) - 5.34e-37 * np.sqrt(Tk)
    return 3 * Tk * keV / g if g > 0 else np.inf


def run():
    out = {}
    # V1 with grid convergence
    for case in ("a", "b"):
        rows = []
        for n in (26, 51, 101, 201, 401):
            r = v1(n, case)
            rows.append(dict(nrho=n, max_rel_err_Te=r["e"], max_rel_err_Ti=r["i"], T0_e_num_exact=r["T0_e"]))
        errs = [r["max_rel_err_Te"] for r in rows]
        order = None
        if case == "b":
            order = float(np.polyfit(np.log([26, 51, 101, 201, 401]), np.log(errs), 1)[0]) * -1
        out["V1" + case] = dict(rows=rows, convergence_order=order)
    # V2 + V3 at the operating point
    g = geometry.build()
    res, pr = T.solve(g, Paux=25e6, H98=1.0)
    Pin = res["Palpha_MW"] + res["Paux_MW"] + res["Pohm_MW"]
    Pout = res["Pedge_flux_MW"] + res["Prad_MW"]
    out["V2"] = dict(P_in_MW=Pin, P_out_MW=Pout, rel_err=(Pin - Pout) / Pin,
                     tauE_s=res["tauE_s"], tau98_s=res["tau98_H1_s"])
    # V3a: uniform-plasma limit, Zeff=1, f=0.85, rad_mult=1, Te=Ti fixed -> per-volume powers
    Tk, n, f = 12.0, 2.5e20, 0.85
    lc = lawson_calc(n, Tk, 1.0, f)
    pa_model = (f * n / 2) ** 2 * T.sigv_BH(Tk) * T.E_ALPHA
    pb_model = T.C_BR * 1.0 * n**2 * np.sqrt(Tk)
    out["V3a_uniform_limit"] = dict(T_keV=Tk, n=n, f=f, Palpha_model=pa_model, Palpha_calc=lc["Pa"],
                                    rel_diff_alpha=pa_model / lc["Pa"] - 1,
                                    Pbr_model=pb_model, Pbr_calc=lc["Pb"], rel_diff_br=pb_model / lc["Pb"] - 1,
                                    Pfus_over_Palpha_model=T.E_FUS / T.E_ALPHA)
    # V3b: feed volume averages of the 1D operating point into the calculator
    navg, Tavg, tau = res["ne_avg"], res["Ti_nw"], res["tauE_s"]
    lc2 = lawson_calc(navg, Tavg, tau, 0.85)
    trip_avg = navg * Tavg * tau
    trip_core = res["ne0"] * res["Ti0"] * tau
    out["V3b_operating_point"] = dict(
        ne_avg=navg, T_nw_keV=Tavg, tauE_s=tau, triple_avg=trip_avg, triple_core=trip_core,
        Q_calc_from_averages=lc2["Q"], Q_1D=res["Q"],
        Pfus_calc_MW=lc2["Pf"] * g["Vtot"] / 1e6, Pfus_1D_MW=res["Pfus_MW"],
        profile_factor=res["Pfus_MW"] / (lc2["Pf"] * g["Vtot"] / 1e6),
        ntau_over_ignition_need_at_Tavg=navg * tau / ntau_req(Tavg, np.inf, 0.85),
        ntau_over_Q1_need_at_Tavg=navg * tau / ntau_req(Tavg, 1.0, 0.85))
    return out


if __name__ == "__main__":
    o = run()
    print(json.dumps(o, indent=1, default=float))
    json.dump(o, open(str(_PortfolioPath(__file__).resolve().parents[2] / 'm12/out/validation.json'), "w"), indent=1, default=float)
