"""Refine the s-alpha first-stability boundary at low shear (adds points to out/salpha_boundary.json)."""
import json, os, numpy as np
from ballooning import alpha_crit, alpha_second
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
f = os.path.join(OUT, "salpha_boundary.json")
res = json.load(open(f))
for s in (0.005, 0.01, 0.03, 0.04, 0.06, 0.07, 0.08, 0.09, 0.12, 0.25, 0.35, 0.45):
    tm = (160 if s < 0.02 else 80) * np.pi
    a1 = alpha_crit(s, amax=4.0, thmax=tm, da=0.01)
    a2 = alpha_second(s, a1, amax=6.0, thmax=tm)
    for k, v in (("s", s), ("alpha1", a1), ("alpha2", a2), ("thmax_over_pi", tm / np.pi)):
        res[k].append(float(v))
    print(s, a1, a2, flush=True)
o = np.argsort(res["s"])
res = {k: [res[k][i] for i in o] for k in res}
json.dump(res, open(f, "w"), indent=1)
