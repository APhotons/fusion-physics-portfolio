"""results_v2.json = results.json (Module 13) + Module 13b sections."""
import os, json
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
r = json.load(open(os.path.join(OUT, "results.json")))
fd = json.load(open(os.path.join(OUT, "check_fd.json")))
q = {t: json.load(open(os.path.join(OUT, f"q0_{t}_H0.10.json"))) for t in ("pos", "neg")}
fine = json.load(open(os.path.join(OUT, "mercier_pos_fine.json")))
keep = ("betap_crit", "betaN", "q0", "q95", "bal_psiN", "s", "alpha", "bal_ratio", "bal_ratio_eq",
        "shoot_unstable_psiN_at_crit", "shoot_unstable_psiN_at_0p97crit", "converged", "DM_min", "DM_min_psiN")
def pick(d): return {k: d[k] for k in keep if k in d} if d else None
r["module13b"] = dict(
    salpha_check=dict(
        verdict="alpha_crit(s=1) = 0.609 is confirmed; the 'about 0.5' in writeup v1 was a misreading of CHT 1978",
        shooting_alpha_crit={"s=0.5": 0.3877, "s=1": 0.6094, "s=1 (th_max 80 pi)": 0.6090},
        finite_difference_dirichlet_box=fd,
        sources_opened=[
            "Connor, Hastie and Taylor 1978 PRL 40, 396 (copy on UCSD Physics 218b course site): eq. 10, BC F -> 0 as |eta| -> infinity, text 'over most of the range it is roughly dp/dr ~ 0.25 B0^2/Rq^2' (alpha ~ 0.5) for a curve 'rather insensitive to shear'",
            "P. Beyer, ITER education lecture 'Ideal MHD stability theory and tokamak operational limits': first stability region alpha < 0.6 s",
            "Taylor and Newton 2015, J. Plasma Phys. lecture notes 'Special topics in plasma confinement' (search excerpt): 'over a range of s, alpha(s) ~ 1/3'"]),
    q0_above_1=dict(
        profiles="p' ~ (1 - psiN) (unchanged); FF' ~ (psiN^2 - 0.1)(1 - psiN^4) (was (1 - psiN^2) in Module 2)",
        beta_scan_definition=q["pos"]["scan_definition"],
        **{t: dict(baseline={k: v for k, v in q[t]["baseline"].items()},
                   scan=q[t]["scan"],
                   ballooning_rmid=pick(q[t].get("ballooning_rmid")),
                   ballooning_req=pick(q[t].get("ballooning_req")),
                   mercier=pick(q[t].get("mercier")) if t == "neg" else None)
           for t in ("pos", "neg")},
        pos_mercier_fine_scan=fine,
        pos_mercier_note="No Mercier crossing among converged equilibria up to beta_p 0.75 (beta_N 2.24, q0 1.07); the family has no converged equilibrium for beta_p 0.80 to 1.05; at beta_p 1.10 (beta_N 3.28, q0 0.80) D_M < 0 at psiN 0.05. Onset lies between beta_N 2.24 and 3.28."))
json.dump(r, open(os.path.join(OUT, "results_v2.json"), "w"), indent=1)
print(os.path.getsize(os.path.join(OUT, "results_v2.json")))
