# Module 4 extension: ion-acoustic waves with mobile ions

## Question
Module 4's PIC code treated ions as a fixed background. With ions free to move, the plasma carries a slow ion-acoustic wave. Does the PIC reproduce its kinetic frequency and Landau damping rate, and how do both depend on the temperature ratio Te/Ti?

## Method
- Code: `ia_pic2species.py` extends Module 4's `pic1d.py` (CIC weighting, FFT Poisson solve, leapfrog) to any number of mobile species. Units: omega_pe = 1, lambda_De = 1, Te = 1; ions have charge +1 and mass mi/me = 100.
- Setup: k lambda_De = 0.3 (one wavelength in the box), 128 cells, dt = 0.25/omega_pe, 2^20 = 1,048,576 particles per species. Electrons and ions both start with density 1 + alpha cos(kx) and a Maxwellian velocity spread, E = 0.
- Theory: the least-damped root of the two-species kinetic dispersion relation 1 + sum_s [1 + zeta_s Z(zeta_s)]/(k lambda_Ds)^2 = 0 (`ia_dispersion.py`).
- Fit: the ion density Fourier mode, fitted to A exp(gamma t) cos(omega t + phi) + c on a late window after faster-damped roots have died away.
- Independent check: `ia_linvlasov.py` solves the same initial-value problem in the linearized Vlasov-Poisson equations with no particles and no noise, and is fitted on the same windows.

## Validation
- Linearized Vlasov on the same fit windows reproduces the kinetic root: Te/Ti = 20 gives omega 0.031249, gamma -0.001539 (root 0.031250, -0.001539); Te/Ti = 10 gives 0.034499, -0.002184 (root 0.034498, -0.002184). So the fit and the windows are not the source of any PIC difference.
- Total energy in every PIC run is conserved to 1.1e-4 or better over 1,400 to 1,600 plasma periods.

## Observed results
| Run | Te/Ti | alpha | omega PIC vs kinetic | gamma PIC / kinetic |
| --- | --- | --- | --- | --- |
| tau10 | 10 | 0.02 | 0.03481 vs 0.03450 (+0.91%) | 0.58 |
| tau20 | 20 | 0.02 | 0.03184 vs 0.03125 (+1.90%) | 0.29 |
| tau20_a01 | 20 | 0.01 | 0.03276 (+4.84%) | 0.39 |
| tau20_a005 | 20 | 0.005 | 0.03543 (+13.4%) | 0.25 |
| tau20_a002h | 20 | 0.002 (Halton start) | 0.03802 (+21.7%) | -0.07 (grows) |
| tau10_a002h | 10 | 0.002 (Halton start) | 0.03681 (+6.71%) | -0.52 (grows) |
| tau3 | 3 | 0.03 | 0.04008 vs 0.04526 (-11.5%) | 0.67 |
| tau3_a01 | 3 | 0.01 | 0.04381 vs 0.04526 (-3.2%) | 0.92 |
| tau1 | 1 | 0.05 | not measurable | not measurable |

- Kinetic roots at mi/me = 100, k lambda_De = 0.3: omega 0.0620, 0.0453, 0.0345, 0.0313 and gamma/omega -0.498, -0.217, -0.063, -0.049 for Te/Ti = 1, 3, 10, 20. The fluid formula with cs^2 = (Te + 3Ti)/mi is 7 to 10% low for Te/Ti = 1 to 3 and within 1.4% at Te/Ti = 20.
- In both alpha = 0.02 runs the PIC follows the linearized Vlasov curve closely for the first oscillation (to about t = 150 to 200), then decays more slowly than it (figure `ia_pic_vs_linear.png`).
- The Te/Ti = 3 runs are fitted on an early window, t = 150 to 350, because this wave damps fast and reaches the noise floor (about 1% of alpha) by t = 500. The damping ratio depends on the window: for alpha = 0.01 it is 0.92, 0.79 and 0.73 on windows 150 to 350, 150 to 450 and 200 to 450; for alpha = 0.03 it is 0.67, 0.56 and 0.46.
- Estimated electron bounce rate over linear damping rate, omega_be/|gamma| with e phi/Te taken as the fitted density amplitude at the window start: 13 to 24 for the Te/Ti = 10 and 20 runs at alpha 0.005 to 0.02; 2.3 (alpha 0.03) and 1.3 (alpha 0.01) at Te/Ti = 3; 3.4 and 6.2 for the alpha 0.002 runs.
- At alpha = 0.002 the mode amplitude is comparable to the particle noise, and the fits return growth rather than damping.
- At Te/Ti = 1 the wave is gone (gamma/omega about -0.5) before any fit window, so no rate was measured.

## Interpretation
- The frequency is right to 1 to 2% where the signal is clean (alpha = 0.02).
- The damping is not. The most likely reason is electron trapping in the wave (the O'Neil effect seen at large amplitude in the Module 4 Landau runs). At Te/Ti = 10 to 20, most of the damping comes from electrons moving near the wave speed (about 0.1 vte). Those electrons bounce in the wave potential many times per damping time (omega_be/|gamma| of 13 to 24), which flattens the distribution where it matters and stalls the damping. The departure from linear theory starting after one or two oscillations fits this picture, since that is about one electron bounce period. The Te/Ti = 3 runs are the test: there the wave damps fast enough that trapping is weak (ratio 1.3 to 2.3), and the measured damping comes back to 0.67 and 0.92 of theory, closer to linear at the smaller amplitude. That supports the trapping reading, though the Te/Ti = 3 numbers move with the fit window.
- Linear theory needs omega_be much smaller than |gamma|, that is e phi/Te well under (gamma/k)^2, about 3e-5 here. A seed that small sits under the noise of a million-particle run, which the alpha = 0.002 runs show directly. So with this particle count, linear ion-acoustic damping cannot be measured cleanly, while the frequency can.
- A direct test with a nonlinear Vlasov run at the same amplitude was done afterwards; see the next section.

## Direct test with a nonlinear Vlasov code (added Dec 12, 6:10 pm)
`ia_vlasov_nl.py` solves the full nonlinear Vlasov-Poisson equations for both species on a grid (64 x points; 2,048 electron and 1,024 ion velocity points; Strang splitting with exact Fourier x-advection and cubic-spline v-advection). It has no particles, so no noise. Same initial condition and fit windows as the PIC.

Observed (gamma as a fraction of the kinetic root, fit windows as above):

| Te/Ti | Vlasov, alpha = 1e-5 | Vlasov, alpha = 0.02 | PIC, alpha = 0.02 |
| --- | --- | --- | --- |
| 10 | 1.000 (omega 0.034503 vs 0.034498) | 0.38 | 0.58 |
| 20 | 1.000 (omega 0.031255 vs 0.031250) | 0.03 | 0.29 |

- At alpha = 1e-5 the nonlinear code reproduces the linear damping rate to 0.04%.
- At alpha = 0.02, the same amplitude as the PIC, the nonlinear code also stops damping, and its waveform lies on top of the PIC's for the first five to six oscillations (figure `ia_vlasov_check.png`).

Interpretation: this settles the main question. The weak damping in the PIC is real nonlinear physics at that amplitude (particles trapped in the wave), not a bug or a fitting problem. The PIC damps somewhat faster than the noise-free code late in the run.

## Collision scan (added Dec 12, 6:30 pm)
Hypothesis: PIC particle noise acts like weak collisions that slowly refill the flattened part of the electron distribution. Test: add a Krook term to the Vlasov electrons (relaxation toward a local-density Maxwellian at rate nu_e, conserving density) and scan nu_e at alpha = 0.02.

Observed (gamma / kinetic gamma):

| nu_e [omega_pe] | Te/Ti = 20 | Te/Ti = 10 |
| --- | --- | --- |
| 0 | 0.03 | 0.38 |
| 0.0003 | 0.05 | |
| 0.001 | 0.10 | 0.41 |
| 0.003 | 0.26 | 0.54 |
| 0.004 | 0.35 | 0.61 |
| PIC (alpha 0.02) | 0.29 | 0.58 |

- Te/Ti = 20: the PIC value is bracketed by nu_e = 0.003 and 0.004 (about 0.0033 by linear interpolation).
- Te/Ti = 10: bracketed by nu_e = 0.003 (0.54) and 0.004 (0.61); about 0.0035 by linear interpolation.

Interpretation: one effective collision rate, about 0.003 to 0.004 omega_pe, accounts for the PIC damping at both temperature ratios, which supports the noise-as-collisions picture. A Krook term is a crude collision model, and this does not prove that noise is the mechanism; it shows the PIC behaves like a weakly collisional plasma with a rate of that size (figure `ia_collision_scan.png`).

## Measuring the PIC's own noise (added Dec 12, 6:50 pm)
`ia_noise_diffusion.py` runs the same PIC setup with no wave (thermal plasma, Te/Ti = 20, 2^20 electrons, lattice start) and tracks how far each electron's velocity wanders.

Observed:
- The mean square velocity change of electrons with |v| < 0.3 vte grows about 4.5x per 100/omega_pe up to t = 500, then roughly linearly: 5.7e-4 vte^2 at t = 800 and 5.2e-3 vte^2 at t = 1,600 (figure `ia_noise_diffusion.png`).
- Late-time diffusion coefficient (fit t = 800 to 1,600): D = 3.0e-6 vte^2 omega_pe.
- Two ways to turn D into a rate: the time to diffuse across the trapping width, D / dv_trap^2 with dv_trap = 2 sqrt(e phi/Te) = 0.24, gives 5e-5 omega_pe; the rate at which diffusion smooths out fine phase-space filaments, (k^2 D)^(1/3), gives 6.5e-3 omega_pe.

Interpretation: the fitted Krook rate (0.003 to 0.004) is about 60x larger than the trap-crossing estimate but within a factor of 2 of the filament-smoothing estimate. The second comparison is the more relevant one if what the noise destroys is the fine structure that keeps the wave from damping, but this is an order-of-magnitude argument, not a proof. The early growth of the noise is consistent with the known weakness of ordered (lattice) quiet starts, which are slowly disrupted by numerical instability; it also fits the PIC drifting away from the noise-free Vlasov curve late in the run rather than early.

## Does the loading method matter? (added Dec 12, 7:00 pm)
Observed: the same Te/Ti = 20, alpha = 0.02 PIC run with a Halton start (positions and velocities from different low-discrepancy sequences, so no ordered beams) gives gamma / kinetic = 0.35 against 0.29 for the lattice start, with omega 0.03189 vs 0.03184. Ion density mode / alpha at t = 800, 1,200, 1,590: Halton 0.68, 0.56, 0.39; lattice 0.64, 0.57, 0.32; noise-free Vlasov 0.73, 0.71, 0.70.

Interpretation: the extra late damping is not specific to the ordered lattice start; both loadings drift away from the noise-free result at a similar rate.

## Limitations
- One wavenumber and one mass ratio (mi/me = 100, not 3,672 for deuterium).
- The trapping estimate uses a simple amplitude measure, not the potential at the resonance.
- The Te/Ti = 3 fits use a short window and shift with it by up to 0.2 in the damping ratio.

## Files
`ia_pic2species.py`, `ia_dispersion.py`, `ia_linvlasov.py`, `ia_run.py`, `ia_analyze.py`, `ia_final.py` (analysis and figures), `results_ion_acoustic_v2.json`, `ia_vlasov_nl.py`, `ia_vlasov_compare.py`, `results_vlasov_check.json`, `ia_vlasov_check.png`, `ia_collision_scan.py`, `results_collision_scan.json`, `ia_collision_scan.png`, `ia_noise_diffusion.py`, `results_noise_diffusion.json`, `ia_noise_diffusion.png`, `ia_pic_vs_linear.png`, `ia_damping_vs_trapping.png`.
