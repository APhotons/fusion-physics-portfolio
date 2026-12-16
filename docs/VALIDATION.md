# Validation notes

Repository preparation checks, December 15, 2026.

## Checks rerun during preparation

Environment: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, CPU only.

`python -m unittest discover -s tests -v` passed all five checks:

| Check | Observed result | Acceptance criterion |
| --- | --- | --- |
| Grad-Shafranov analytic equilibrium on 33/65/129 grids | Fitted convergence order 2.17281 | Between 1.8 and 2.3; finest-grid RMS error less than one tenth of the coarsest |
| Boris pusher in a uniform magnetic field, 5,000 steps | Maximum relative energy drift 1.588e-14 | Below 1e-11 |
| Cold two-stream PIC, 8,192 particles and 128 cells | Growth rate 0.352469 versus analytic 0.353553, 0.307% relative difference | Below 2% |
| Landau root at k lambda_D = 0.5 | Real and imaginary parts agree with 1.4156619 - 0.1533595i to six decimal places | Six decimal places |
| 2D cloud-in-cell deposition | Total deposited charge conserved; periodic translation leaves density unchanged | Floating-point tolerances in the test |

The isolated-run wrapper also completed `pic2d --quick --only val` and `pic1d --quick --only validation`. The 1D validation reported a main cold two-stream growth-rate error of -0.083%, with additional wavenumber-scan comparisons and figures. The 2D run generated cold-plasma and upper-hybrid validation outputs. Both ran in separate `.check-runs/` copies; the original reference outputs were preserved.

## Saved-study benchmarks

The headline values in the main README, including the equilibrium order 2.02 and the refined guiding-center mode errors below 0.6%, come from the original saved reports and results. They use different resolutions and fitting windows from the fast checks above. Those full-resolution calculations were not all rerun during repository preparation.

TokaMaker, GPU execution, Numba-dependent ripple kernels, and the extended transport and stability studies were not rerun in this preparation environment. Their saved outputs and limitations are retained for inspection. A successful fast check is evidence about the specific limit tested, not validation of every configuration or interpretation in the portfolio.

## Portability changes

Machine-specific paths were replaced with paths relative to the cloned repository. A downstream transport reference was corrected to the included TokaMaker export in `m10/tm_run/`. The model equations and numerical algorithms were preserved. Transient process logs, Python caches, and copies of third-party teaching materials were excluded. New root documentation, a module index, five analytic/conservation checks, and an isolated-run wrapper were added.
