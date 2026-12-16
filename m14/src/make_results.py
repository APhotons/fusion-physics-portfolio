"""make_results.py : compact results.json from out/study.json."""
import json, os
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
R = json.load(open(os.path.join(OUT, "study.json")))
v, m2, isl = R["validation"], R["module2"], R["island"]
def g(d, k): return None if d.get(k) is None else round(d[k]["Dprs"], 3)
res = {
 "module": 14, "title": "Tearing modes: classical Delta' for 2/1 and 3/2 in a cylindrical model of the Module 2 equilibrium",
 "validation": {
   "step_profile_cases": [{k: (round(c[k], 6) if isinstance(c[k], float) else c[k]) for k in c} for c in v["cases"]],
   "max_rel_err_step": max(abs(c["rel_err"]) for c in v["cases"]),
   "width_convergence": v["width_conv"], "eps_convergence": v["eps_conv"], "rk4_grid_convergence": v["rk4_conv"],
   "rk4_reference_adaptive_eps1e-4": v["adaptive_eps1e-4"], "smooth_reference": v["smooth_ref"],
   "fit_order_sensitivity_mappingA": m2["A_fit_order_sensitivity"]},
 "wesson_scan_marginal": R["wesson_marginal"],
 "module2": {k: {"info": m2[k]["info"], **{kk: m2[k][kk] for kk in m2[k] if kk != "info"}}
             for k in ["A_q_preserving", "B_current_shape", "W_wesson_equiv"]},
 "island": {k: v2 for k, v2 in isl.items() if k != "cases"},
 "island_cases": {k: {kk: c.get(kk) for kk in ["rs", "Dprs0", "alpha_n", "wsat_over_a_linear", "wsat_cm_linear",
                                               "w_root_over_a", "w_root_cm", "Delta_prime0_per_m", "alpha_per_m2", "tau_s"]}
                  for k, c in isl["cases"].items()},
 "runtime_study_s": R["runtime_s"],
}
ws = [c["wsat_cm_linear"] for c in res["island_cases"].values()]
res["headline"] = {"wsat_2_1_cm_linear_model_range": [round(min(ws), 1), round(max(ws), 1)],
                   "note": "ESTIMATE: linear Delta'(w) model, cylindrical, no bootstrap/NTM, no toroidal coupling"}
json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1, default=float)
print(res["headline"], res["validation"]["max_rel_err_step"])
