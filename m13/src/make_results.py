"""make_results.py : collect everything into out/results.json"""
import os, json, numpy as np
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
L = lambda f: json.load(open(os.path.join(OUT, f)))
bnd, val, main, crit = L("salpha_boundary.json"), L("validation.json"), L("main.json"), L("crit.json")
def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
    if isinstance(o, list): return [clean(v) for v in o]
    if isinstance(o, float) and not np.isfinite(o): return None
    return o
prof = {}
for t in ("pos", "neg"):
    P = np.load(os.path.join(OUT, f"profiles_{t}.npz"))
    keep = ("x", "q", "s", "alpha", "alpha1", "s_eq", "alpha_eq", "DM", "D_suydam", "D_mercier_circ", "unstable_shoot")
    prof[t] = {k: [round(float(v), 6) for v in P[k]] for k in keep}
    m = (P["x"] >= 0.05) & (P["x"] <= 0.95)
    u = P["x"][m][P["unstable_shoot"][m].astype(bool)]
    main["baseline"][t]["ballooning_unstable_psiN_range_shoot"] = [float(u.min()), float(u.max())] if u.size else None
res = dict(
    module="M13: local ideal MHD stability (Mercier, s-alpha ballooning) of the Module 2 equilibria",
    equilibria="ITER-like Miller boundary R0 6.2 m, a 2.0 m, kappa 1.7, delta +/-0.33, B0 5.3 T, Ip 15 MA; p' ~ (1-psiN), FF' ~ (1-psiN)^2",
    criteria_cited=["Mercier 1960 / Greene & Johnson 1962 (Mercier criterion), form of Bauer, Betancourt & Garabedian 1984 as written by Landreman & Jorge 2020 eqs 4.16-4.20",
                    "Suydam 1958 (cylindrical limit)", "Glasser, Greene & Johnson 1975 (D_I normalization, D_M = -D_I)",
                    "Connor, Hastie & Taylor 1978 (s-alpha ballooning equation)", "Troyon et al. 1984 (beta_N limit ~2.8)"],
    salpha_boundary=bnd, validation=val, baseline=main["baseline"], scan_high_beta=main["scan"],
    critical=crit, baseline_profiles=prof)
json.dump(clean(res), open(os.path.join(OUT, "results.json"), "w"), indent=1)
print(json.dumps(clean(main["baseline"]), indent=1))

# magnetic well diagnostic: d2V/dpsi_t2 near the axis at very low beta (beta_p = 0.01)
from run_main import analyse
well = {}
for t, d in (("pos", 0.33), ("neg", -0.33)):
    g, P = analyse(d, 0.01)
    well[t] = {f"Vpp_psiN{z}": float(np.interp(z, P["x"], P["Vtt"])) for z in (0.05, 0.2, 0.5)}
    well[t]["q0"] = g["q0"]
    well[t]["DM_psiN0.05"] = float(np.interp(0.05, P["x"], P["DM"]))
res["magnetic_well_betap0p01"] = dict(units="d2V/dpsi_t^2 in m^3/(Wb/rad)^2; negative = magnetic well", **well)
json.dump(clean(res), open(os.path.join(OUT, "results.json"), "w"), indent=1)
print(well)
