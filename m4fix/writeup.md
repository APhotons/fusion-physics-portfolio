# Module 4: 1D particle-in-cell code and kinetic plasma studies

Manav S. Thompson, Usage sprint, Dec 12, 2026

## Question

Can a short, from-scratch particle-in-cell code reproduce the textbook kinetic results of a collisionless plasma (the two-stream instability, Landau damping and its nonlinear end, and the shut-off of a warm-beam instability) to the accuracy that the exact kinetic theory allows, and how much of that accuracy depends on how the particles are loaded?

## Method

The code (`pic1d.py`) follows electrons on a periodic line with a fixed ion background. Units: omega_p = 1 (total electron plasma frequency), eps0 = 1, q/m = -1. Lengths are in Debye lengths for Maxwellian runs (vth = 1) and in v0/omega_p for beam runs (v0 = 1). Each step deposits charge with cloud-in-cell (linear) weights, solves Poisson's equation with an FFT (E_k = -i rho_k / k, optional division by the CIC shape factor S(k)^2), interpolates E back with the same weights and advances particles with leapfrog. Every step records field energy, kinetic energy, momentum and the complex Fourier amplitude of selected modes. Theory (`dispersion.py`) uses Z(zeta) = i sqrt(pi) w(zeta) with w = scipy.special.wofz, which is already the Landau-continued function, and solves for complex roots with a 2D root finder (continuation in k for Landau, bracketing on the imaginary axis for the symmetric two-stream root, which is purely growing).

"Quiet start" means evenly spaced positions and velocities from the inverse normal CDF evaluated on a bit-reversed (van der Corput) sequence; "random" means ordinary pseudo-random sampling. Density perturbations 1 + alpha cos(kx) are imposed by an exact inverse-CDF displacement, so large alpha is still exact.

Fits: growth and damping rates come from a least-squares fit of log|E_k| (or of the mode field energy with an oscillating factor for Landau damping) over a window where the mode is clearly linear. The fit windows, standard errors and the spread across shifted windows are saved in `results.json`.

## Validation A: cold two-stream (observed numbers)

Two cold beams at +/- v0, 262,144 particles, 64 cells, dt = 0.05, seed 1e-8, quiet loading.

| Case | Measured gamma / omega_p | Theory | Error |
|---|---|---|---|
| k v0 = sqrt(3/8), standard Poisson solve | 0.35326 | 0.35355 | -0.083% |
| Same, with CIC shape-factor correction | 0.35354 | 0.35355 | -0.003% |
| Same correction, dt = 0.1 | 0.35366 | 0.35355 | +0.029% |

The fit covers 10.2 e-folds of growth. Total momentum stays at 1.7e-15 and total energy drifts 1.4e-7 during the linear phase (1.8e-3 over the whole run, including saturation).

Growth rate against k (seed 1e-6): within 0.09% of the cold-beam dispersion relation for k v0 from 0.3 to 0.9 (seven values). At k v0 = 0.2 the measured rate is 17.8% low (0.153 vs 0.186), with only 3.5 e-folds in the fit window. A rerun that also recorded modes 2 and 3 shows the problem: this box also holds 2k and 3k, which grow faster (theory 0.308 and 0.353), and by t = 80 mode 2 has overtaken mode 1. Before that, mode 1 first dips for about 20 / omega_p while the decaying root dies away. Fits over fixed windows range from 0.155 to 0.212 (-17% to +14%), so this point cannot be measured cleanly in this setup; a larger seed or filtering the harmonics would be needed.

## Study 1: Landau damping (observed numbers)

Maxwellian electrons, 2,097,152 particles, 64 cells, dt = 0.05, quiet start. Amplitude alpha chosen per k so the mode stays linear over the fit window.

| k lambda_D | omega theory | omega PIC | error | gamma theory | gamma PIC | error |
|---|---|---|---|---|---|---|
| 0.3 | 1.1598 | 1.1596 | -0.02% | -0.01262 | -0.01253 | -0.74% |
| 0.4 | 1.2851 | 1.2845 | -0.05% | -0.06613 | -0.06650 | +0.56% |
| 0.5 | 1.4157 | 1.4147 | -0.07% | -0.15336 | -0.15404 | +0.45% |
| 0.6 | 1.5457 | 1.5448 | -0.06% | -0.26411 | -0.26524 | +0.43% |

Every frequency is within 0.07% and every damping rate within 0.74% of the exact kinetic root. Two independent fitting methods (peak envelope, total field energy) agree with the main fit to within 0.4% for every row.

**Nonlinear Landau damping** (k lambda_D = 0.5, 1,048,576 particles, 128 cells, run to t = 80):

- alpha = 0.1: the field energy first damps at gamma = -0.116 (linear theory -0.153), reaches a minimum of 8.2e-5 of its starting value at t = 39.8, then stops falling and stays between about 6e-5 and 1e-4 of its starting value to the end of the run. Initial bounce period 19.9 / omega_p.
- alpha = 0.5: the field first damps faster, gamma = -0.230, reaches a minimum of 1e-3 of its start at t = 15.3, then grows again at +0.072 to a maximum at t = 41.3, and oscillates after that. Initial bounce period 8.9 / omega_p. Energy drift over the run 4.4e-4.

## Study 2: warm two-stream (observed numbers)

Two drifting Maxwellians with thermal spread vt, at the cold fastest-growing k v0 = 0.612, 524,288 particles, seed 1e-5.

| vt / v0 | gamma theory | gamma PIC | error |
|---|---|---|---|
| 0.1 | 0.3494 | 0.3488 | -0.18% |
| 0.2 | 0.3343 | 0.3336 | -0.23% |
| 0.3 | 0.3012 | 0.3012 | -0.01% |
| 0.4 | 0.2435 | 0.2427 | -0.31% |
| 0.5 | 0.1604 | 0.1599 | -0.32% |
| 0.55 | 0.1100 | 0.1099 | -0.15% |
| 0.6 | 0.0541 | 0.0539 | -0.33% |
| 0.62 | 0.0302 | 0.0300 | -0.93% |
| 0.66 | 0 (stable) | no growth (factor 7.3) | stable as predicted |
| 0.7 | 0 (stable) | no growth (factor 7.5) | stable as predicted |

Theory puts the shut-off at vt / v0 = 0.644 for this k. The simulation grows by 804x at 0.62 and does not grow (under 8x, the noise level) at 0.66. The Penrose criterion gives 0.765 as the spread above which no k at all is unstable. The root finder confirmed the growing root is purely imaginary (real part under 1e-15) at vt = 0.2, 0.4 and 0.6.

The vt = 0 row of this scan measured 0.234, 34% below theory, even though the dedicated cold validation above gives 0.08%. A rerun of that exact case (Dec 12, noon) shows why: its automatic fit window ran to t = 44.2, by which point the mode had reached saturation (log10 |E_k| of -0.2). Fitting the same run over fixed windows gives 0.3546 for t = 15 to 25 (+0.29%) and 0.3530 for t = 17 to 30 (-0.16%), so the outlier was a fitting error, not physics.

## Study 3: particle noise and quiet start (observed numbers)

Thermal plasma, no perturbation, mean field energy over t = 10 to 60.

| Particles | Random loading | Quiet start | Thermal-equilibrium theory |
|---|---|---|---|
| 4,096 | 3.5e-2 | 5.7e-3 | 2.1e-2 |
| 16,384 | 6.0e-3 | 5.5e-4 | 5.2e-3 |
| 65,536 | 1.6e-3 | 2.3e-5 | 1.3e-3 |
| 262,144 | 3.3e-4 | 7.9e-7 | 3.2e-4 |
| 1,048,576 | 1.4e-4 | 3.9e-8 | 8.1e-5 |

Log-log slope of noise against N: -1.01 for random loading, -2.19 for quiet start.

Cold two-stream started from the same 1e-6 seed: random loading with 1,048,576 particles shows only 1.1 e-folds of clean growth and a fitted rate 62% low; with 65,536 random particles no fit was possible. A quiet start with 65,536 particles shows 8.5 e-folds (5.7 decades resolved), with a fitted rate 16% low over a long window.

## Interpretation

- The code reproduces kinetic theory to the accuracy the fits allow: under 0.1% on the cold two-stream rate and under 1% on Landau damping and warm growth. Landau damping is a purely kinetic effect (no fluid model has it), so matching the exact roots of the Z-function dispersion relation is a strong test.
- The shape-factor correction shrinks the cold two-stream error from 0.08% to 0.003%, so most of the remaining error in the standard solve comes from the grid smoothing the field, not from the time step.
- In the nonlinear runs, damping stops because electrons near the wave's phase velocity get trapped and bounce in the potential well. That is why the time to the first minimum (39.8 and 15.3) scales with the bounce period (19.9 and 8.9). The alpha = 0.5 regrowth is the trapped-particle oscillation that O'Neil (1965) predicted and that Vlasov codes show for this standard test case.
- Thermal spread kills the two-stream instability because the beams stop looking like two separate humps; the simulation shuts off between 0.62 and 0.66, bracketing the theory value of 0.644.
- Random-loading noise scales as 1/N, as expected for shot noise, and sits near the thermal-equilibrium level. Quiet start scales as about 1/N^2 and is 3,500x quieter at a million particles. For a small seed, the choice of loading matters more than a 16x increase in particle count.
- The two low rates are now explained: the vt = 0 warm row was a fit window that ran into saturation, and the k v0 = 0.2 point is contaminated by faster-growing harmonics of the same box.

## Limitations

- 1D, electrostatic, ions fixed, no collisions, periodic boundaries.
- The noise "theory" column is the thermal-fluctuation estimate for an equilibrium plasma; the random-loading runs start above it and relax toward it, so the comparison is approximate.
- The GPU (CuPy) path in `pic1d.py` has not been run.

## Next steps

- Rerun k v0 = 0.2 with a seed of 1e-3 or with modes 2 and 3 filtered, to get a clean point.
- Add mobile ions for the ion-acoustic wave and its damping.
- Move to 2D (Module 6) for an instability that needs two dimensions.

## Sources

- O'Neil (1965), Collisionless damping of nonlinear plasma oscillations, Physics of Fluids 8, 2255.
- Birdsall and Langdon, Plasma Physics via Computer Simulation (1991), chapters on CIC weighting and quiet starts.
