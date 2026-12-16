# Module 2: Fixed-boundary Grad-Shafranov equilibrium solver

A from-scratch solver for the Grad-Shafranov equation inside a prescribed tokamak
plasma boundary, validated against the Solov'ev analytic equilibrium of Cerfon and
Freidberg (2010), then used for an ITER-like shaping study.

## Files

| File | What it is |
|---|---|
| `gs_solver.py` | The library: boundaries, finite-difference operator, Picard solver, diagnostics, Solov'ev solution |
| `run_all.py` | Reproduces every figure and every number in `results.json` and `writeup.md` |
| `results.json` | All numbers (validation errors, convergence table, diagnostics, scans) |
| `writeup.md` | Short report: question, method, validation, results, interpretation, limitations |
| `solovev_validation.png` | Computed vs analytic flux surfaces, error map, q profile check |
| `convergence.png` | Error vs grid spacing (second-order convergence) |
| `iter_like_equilibrium.png` | ITER-like flux surfaces, q, pressure and current profiles |
| `shaping_scan.png` | q95 and edge q vs elongation and triangularity, with the engineering formula |
| `negative_triangularity.png` | delta = +0.33 vs delta = -0.33 at the same current |

## Running

From the repository root, follow the shared [environment setup](../README.md#run-the-fast-checks), then run:

```bash
python scripts/run_study.py equilibrium --quick
```

The wrapper copies this study to `.check-runs/` before running it, preserving the stored reference outputs. For a full run, omit `--quick`; inspect `run_all.py` for study selection options.

## Using the library yourself

```python
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics

b = MillerBoundary(R0=6.2, a=2.0, kappa=1.7, delta=0.33)
prof = PolyProfiles(PolyProfiles.power(1, 1),   # p'   ~ (1 - psiN)
                    PolyProfiles.power(2, 1))   # FF'  ~ (1 - psiN^2)
eq = solve_equilibrium(b, nR=129, Ip=15e6, betap=0.65, B0=5.3, profiles=prof, R0=6.2, a=2.0)
d, psiN, q = diagnostics(eq)
print(d["q0"], d["q95"], d["q_edge"], d["li3"], d["betat"])
```

`nR` is the number of grid points in R (the Z count is chosen to make square cells).
Any closed boundary can be used through `LevelSetBoundary(func, bbox, center)`, where
`func(R, Z)` is negative inside; that is how the Solov'ev boundary is handled.

## How it works (one paragraph)

The plasma sits on a rectangular grid. Nodes inside the boundary are unknowns; when a
5-point stencil arm would cross the boundary it is shortened to end exactly on it
(Shortley-Weller), where psi = 0. The sparse matrix is factorised once with SuperLU and
reused. For nonlinear profiles, p'(psi) and FF'(psi) are polynomials in normalised flux
whose two amplitudes are reset every Picard iteration to hit the target plasma current
and poloidal beta. Diagnostics trace flux surfaces with rays from the magnetic axis on a
bicubic spline of psi (extended a few cells past the boundary with local least-squares
fits) and compute q as the field-line integral q = (F / 2 pi) times the loop integral of
dl / (R |grad psi|).
