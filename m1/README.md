# Module 1: Build Your Own Tokamak (TokaMaker)

Columbia's Build Your Own Tokamak project worked as plain Python scripts with TokaMaker (Open FUSION Toolkit). See `writeup.md` for the question, numbers and interpretation, `INSTALL.md` for how TokaMaker was installed, and `project_brief.md` for what the Columbia slides and notebook ask for.

## Files

| File | What it is |
|---|---|
| `scripts/smoke_template.py` | The Columbia Colab template, unchanged values, run as a script (install check) |
| `scripts/iter_baseline.py` | OFT's official ITER example (real coils and vessel) with shape analysis |
| `scripts/iter_tune.py` | Same machine at 15 MA, scan of pressure and current-profile shape |
| `scripts/byot.py` | The notebook's design exercise: `design` mode tunes beta_p and l_i and scores the nine project goals; `scan` mode re-solves one fixed machine over a grid of shapes |
| `scripts/plot_scan.py` | Draws `shaping_scan.png` from the scan results |
| `configs/*.json` | Every design tried: `iterlike_v1` to `v7`, `my_tokamak_nt_v1` to `v3`, `shaping_scan` |
| `runs/` | Logs and per-design results (`runs/design/*_results.json`, `runs/scan/shaping_scan_scan.json`) |
| `iter_ref/ITER_geom.json` | ITER coil and vessel geometry from the OFT example |
| `results_*.json` | Copies of the main results quoted in the writeup |
| `*.png` | ITER example, ITER-target design v7, own negative-triangularity design v3, shaping scan |

## Running (Linux or Windows with WSL Ubuntu, Python 3.12 or newer)

```bash
python3 -m venv ~/oft-venv && source ~/oft-venv/bin/activate
pip install OpenFUSIONToolkit==26.9 triangle numpy scipy matplotlib
python -u scripts/iter_baseline.py iter_ref/ITER_geom.json runs/iter_base
python -u scripts/byot.py design configs/iterlike_v7.json runs/design
python -u scripts/byot.py design configs/my_tokamak_nt_v3.json runs/design
python -u scripts/byot.py scan configs/shaping_scan.json runs/scan
python scripts/plot_scan.py runs/scan/shaping_scan_scan.json shaping_scan.png
```

Each design solve takes seconds to about a minute; the 16-case scan takes about two minutes. A config may carry an optional `shape_aim` block: the solver aims its boundary constraint at that shape while the nine goals are still scored against `targets` (used for `my_tokamak_nt_v2` and `v3`).
