"""validate.py : Module 15 checks.
V1  constant-density attenuation reproduces exp(-n sigma L): (a) a slab, (b) the real chord with flat
    profiles inside the LCFS (L = in-plasma chord length on the same grid).
V2  drag-only slowing of one 1 MeV deuteron in uniform plasma vs analytic Stix:
    (a) independent RK4 integration of dE/dt = -(2E/tau_s)(1+(Ec/E)^1.5), to E -> 1e-6 E0, vs
        tau_s ln(1+(E0/Ec)^1.5)/3; (b) the production code path (follow(), GC orbit + exact drag
        steps, flat plasma) vs the analytic time to 1.5 T and the analytic Stix ion fraction.
"""
from pathlib import Path as _PortfolioPath
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/src'))
from nbi import sigma_stop, attenuate, tau_s, E_crit, stix_time, stix_ion_fraction, KEV, M_D
from field import ShapedField
import beam, slow

OUT = os.path.join(os.path.dirname(HERE), "out")
res = {}

# V1a slab
n, T, L = 1e20, 20.0, 3.0
sig = sigma_stop(500.0, n, T)
s = np.linspace(0, L, 3001)
I, _ = attenuate(s, np.full(s.size, n), np.full(s.size, sig))
res["V1a_slab"] = dict(sigma_m2=float(sig), I_code=float(I[-1]), I_exact=float(np.exp(-n * sig * L)),
                       rel_err=float(I[-1] / np.exp(-n * sig * L) - 1))
# V1b chord with flat profile inside the LCFS
f = ShapedField(os.path.join(OUT, "eq_pos.npz"))
c = beam.chord(f)
inside = c["psiN"] < 1
ne = np.where(inside, n, 0.0)
sigc = np.full(c["s"].size, sigma_stop(500.0, n, T))
I, _ = attenuate(c["s"], ne, sigc)
ds = c["s"][1] - c["s"][0]
L_in = float(np.sum(inside) * ds)
res["V1b_chord_flat"] = dict(L_in_m=L_in, I_code=float(I[-1]), I_exact=float(np.exp(-n * sig * L_in)),
                             rel_err=float(I[-1] / np.exp(-n * sig * L_in) - 1), ds_m=ds,
                             note="trapezoid edges at the LCFS crossings differ from the cell count by at most n*sigma*ds per crossing")

# V2a independent ODE
ts, Ec = float(tau_s(n, T)), float(E_crit(T))
E0 = 1000.0
def rhs(E): return -(2 * E / ts) * (1 + (Ec / E) ** 1.5)
E, t, h = E0, 0.0, ts * 1e-5
Eend = 1e-6 * E0
while E > Eend:
    hh = h if E > 1e-2 * Ec else h * 1e-2
    k1 = rhs(E); k2 = rhs(max(E + .5 * hh * k1, 1e-30)); k3 = rhs(max(E + .5 * hh * k2, 1e-30)); k4 = rhs(max(E + hh * k3, 1e-30))
    Enew = E + hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    if Enew <= Eend:
        t += hh * (E - Eend) / (E - Enew); E = Eend; break
    E, t = Enew, t + hh
t_an0 = ts / 3 * np.log(1 + (E0 / Ec) ** 1.5)
t_an_end = stix_time(E0 / Ec, ts, Eend / Ec)
res["V2a_drag_ode"] = dict(tau_s_s=ts, Ec_keV=Ec, E0_over_Ec=E0 / Ec, t_rk4_s=t, t_analytic_to_zero_s=float(t_an0),
                           rel_err_vs_to_zero=float(t / t_an0 - 1), rel_err_vs_same_endpoint=float(t / t_an_end - 1))

# V2b production code path, flat plasma, one ion born at the core
d = np.load(os.path.join(OUT, "birth_1000keV.npz"))
i = int(np.argmin(d["psiN_birth"]))
r = slow.follow(f, d["R"][i:i + 1], d["phi"][i:i + 1], d["Z"][i:i + 1], d["vpar"][i:i + 1], d["mu"][i:i + 1],
                1000.0, n_tr=20, flat=(n, T))
t_exp = float(stix_time(E0 / Ec, ts, 1.5 * T / Ec))
fi_exp = float(stix_ion_fraction(E0 / Ec, 1.5 * T / Ec))
res["V2b_code_flat"] = dict(t_code_s=float(r["t_end"][0]), t_analytic_to_1p5T_s=t_exp,
                            rel_err_time=float(r["t_end"][0] / t_exp - 1),
                            dt_phys_s=float(r["dt_sim"] * r["K"][0]),
                            ion_frac_code=float(r["Wi"][0] / r["E0"][0]), ion_frac_analytic=fi_exp,
                            ion_frac_analytic_to_zero=float(stix_ion_fraction(E0 / Ec)),
                            closure=float(r["closure"][0]), status=int(r["status"][0]))
json.dump(res, open(os.path.join(OUT, "validation.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
