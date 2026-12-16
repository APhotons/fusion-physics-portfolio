"""collect.py : gather Module 15 outputs into out/results.json."""
from pathlib import Path as _PortfolioPath
import os, json, glob
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
beam = json.load(open(os.path.join(OUT, "beam.json")))
for b in beam["beams"].values():
    b.pop("dep_hist_psiN_edges", None)
res = dict(module=15, title="Neutral beam heating in the Module 2 ITER-like equilibrium (delta = +0.33)",
           equilibrium=json.load(open(str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/out/eq_summary.json')))["pos"],
           beam=beam, validation=json.load(open(os.path.join(OUT, "validation.json"))), slowing={}, convergence={})
for E in (100, 500, 1000):
    res["slowing"][f"{E}keV"] = json.load(open(os.path.join(OUT, f"slow_{E}keV.json")))
for p in sorted(glob.glob(os.path.join(OUT, "slow_1000keV_*.json"))):
    res["convergence"][os.path.basename(p)[:-5]] = json.load(open(p))
json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1)
print("ok")
