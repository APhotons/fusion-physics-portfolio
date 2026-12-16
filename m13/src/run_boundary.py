"""Compute the s-alpha first (and second) stability boundaries by shooting. Saves out/salpha_boundary.json"""
import json, os, time, numpy as np
from ballooning import alpha_crit, alpha_second
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
S = np.r_[0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4, 2.8, 3.2, 3.6, 4.0]
res = dict(s=[], alpha1=[], alpha2=[], thmax_over_pi=[])
t0 = time.time()
for s in S:
    tm = 80 * np.pi if s < 0.3 else 40 * np.pi
    a1 = alpha_crit(s, amax=4.0, thmax=tm, da=0.01 if s < 0.3 else 0.02)
    a2 = alpha_second(s, a1, amax=6.0, thmax=tm) if np.isfinite(a1) else np.nan
    for k, v in (("s", s), ("alpha1", a1), ("alpha2", a2), ("thmax_over_pi", tm / np.pi)):
        res[k].append(float(v))
    print(f"s={s:.2f} a1={a1:.4f} a2={a2:.3f} t={time.time()-t0:.0f}s", flush=True)
    json.dump(res, open(os.path.join(OUT, "salpha_boundary.json"), "w"), indent=1)
