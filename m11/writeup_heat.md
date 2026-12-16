# Module 11 extension: energy scattering and the ion heat diffusivity

## What was done

Module 11 measured ion particle diffusion with pitch-angle (Lorentz) collisions only, for monoenergetic ions. This extension keeps the same field, pusher and launch surface (circular tokamak, R0 = 1.7 m, a = 0.5 m, B0 = 2 T, q = 1 + 2 (r/a)^2, ions start on r = 0.25 m where eps = 0.147 and q = 1.5) and adds three things.

1. **Energy scattering.** The collision step is now the full test-particle Monte Carlo operator of Boozer and Kuo-Petravic (1981) against a Maxwellian deuteron background at temperature T. With x = v / v_T, v_T = sqrt(2T/m) and G(x) the Chandrasekhar function:
   - pitch: lambda -> lambda (1 - nu_D dt) + s1 sqrt((1 - lambda^2) nu_D dt), with nu_D = nuhat [erf(x) - G(x)] / x^3
   - energy: E -> E - 2 nu_E dt [E - (3/2 + E dln(nu_E)/dE) T] + 2 s2 sqrt(T E nu_E dt), with nu_E = 2 nuhat G(x) / x
   - s1, s2 = +1 or -1 at random; negative E is reflected. For this nu_E the drift term simplifies to -2 nu_E dt T [x^2 - x erf'(x) / (2G)], which is what detailed balance requires for the energy diffusion 4 T E nu_E. Markers with nu_D dt > 0.25 (very slow ones, about 1%) get a fresh random pitch.
   - Rates follow Helander and Sigmar conventions; nuhat = n e^4 lnL / (4 pi eps0^2 m^2 v_T^3).
2. **Maxwellian test population.** Each run launches deuterons with Maxwellian energies at T = 10 eV (rho_T / a = 6.5e-4, chosen so that finite orbit width stays small, as Module 11 found was needed at high collisionality). Each RK4 orbit step is followed by n_c collision substeps with nuhat dt <= 0.02.
3. **Heat diffusivity.** I use chi_i = L_hh, the coefficient in q = -n chi dT/dr at fixed pressure, where q is the conductive heat flux (energy flux minus (5/2) T times particle flux). For a random walk this is a Green-Kubo coefficient: chi = (1/2) d/dt of the variance of X_g, where X_g adds up (x^2 - 5/2) times each step's change in minor radius r, with x^2 = E/T at the time of the step. The particle D is the same estimator with weight 1. The weight (x^2 - 5/2) is the heat-flux weight that pairs with a temperature gradient at constant pressure.

**Collisionality.** nu*_i = sqrt(m/T) q R0 / (tau_i eps^1.5) with the Hinton-Hazeltine collision time tau_i = 3 sqrt(m) T^1.5 (4 pi eps0)^2 / (4 sqrt(pi) n e^4 lnL). In code units 1/tau_i = 0.532 nuhat. This is about 1.2 times the "nu*" used in the original Module 11 runs (which used the pitch-angle rate of a thermal-speed ion).

**Formula for comparison.** Chang and Hinton, Phys. Fluids 25, 1493 (1982), with no impurities (alpha = 0):

chi_CH = sqrt(eps) rho_theta^2 / tau_i x { (0.66 + 1.88 sqrt(eps) - 1.54 eps) / (1 + 1.03 sqrt(nu*) + 0.31 nu*) x <B0^2/B^2> + 0.59 nu* eps / (1 + 0.74 nu* eps^1.5) x (<B0^2/B^2> - 1/<B^2/B0^2>) }

with rho_theta = v_T / (e B_theta / m), B_theta = B0 r / (q R0), and B0 the field on axis. On this surface rho_theta = 3.29 mm, <B0^2/B^2> = 1.0226 and 1/<B^2/B0^2> = 0.9797 (volume-weighted surface averages). Source caveat: I could not read the 1982 paper itself (paywalled). The coefficients and the definitions of tau_i, nu* and rho_theta are taken from the Chang-Hinton routine in the XGC analysis library (PPPL), which labels it "Chang-Hinton 1982". The PS coefficient appears there as 0.59; I have seen 0.58 quoted elsewhere and could not settle which is original.

## Validation of the operator (no field motion)

- **Hot beam** (100,000 markers, E0 = 4 T, lambda0 = 0.8, nuhat dt = 0.02): mean energy reached within 2% of 1.5 T by nuhat t = 12.6; at nuhat t = 40 it was 1.506 +- 0.004 T (late-time average 1.503, +0.19%). <E^2> = 3.77 vs 3.75 for a Maxwellian. <lambda^2> = 0.337 (1/3 isotropic).
- **Cold beam** (E0 = 0.2 T): within 2% by nuhat t = 8.4; final 1.506 +- 0.004 T (late average +0.26%), <E^2> = 3.78.
- **Shape.** Kolmogorov-Smirnov distance from the Maxwellian energy law was 0.0049 (hot) and 0.0045 (cold). A Maxwellian start held for 1,000 steps stayed at 1.5004 +- 0.0027 T but KS flagged a small shape bias (distance 0.0040, p = 0.003, largest near E = 0.03 T). Halving the step four times (nuhat dt = 0.005) removed it (distance 0.0024, p = 0.22). Mean-energy bias grows with step size: 1.5087 at nuhat dt = 0.05 and 1.5172 at 0.1. The transport runs use 0.02.
- **Pitch-angle part.** With energy scattering switched off at x = 1, the new kick produced numbers identical to the original Module 11 lorentz_kick on the same random seeds. Over 12 seeds, <lambda> stayed within 2 standard errors of lambda0 exp(-nu t) at 97.5% of sample times (rms deviation 0.85 s.e.), and <lambda^2> at 95.5% (rms 1.02 s.e.).
- **Rates.** One short step with 4 million markers: the energy diffusion matched 4 T E nu_E to 0.3% or better at x = 0.5, 1, 2; the energy drift matched the formula within 1 to 2 standard errors.
- **In the transport runs** the mean energy stayed at 1.50 to 1.51 T, and the RK4 energy error per orbit step was at most 1.3e-8.

## Estimator check

The first scan used the canonical radius r* (as in Module 11) and a fit from t = 0. The r* slope kept falling with time lag (for example 1.9e-4 to 1.1e-4 m^2/s at nu* = 0.1), because r* contains a bounded term proportional to v_par that only decorrelates on the slow pitch-scattering time of fast passing ions. The geometric radius r settled much faster. The final numbers therefore use r and X_g, averaged over all time origins and particles, with the slope fitted over lags of 0.3 to 0.5 of the run. Changing the lag window to 0.2-0.3, 0.4-0.5 or 0.5-0.6 changed D and chi by at most 4% in the full-operator runs (up to 8% in the pitch-only runs at nu* = 1 and 100). Errors are bootstrap over particles (200 resamples) and do not include this window effect.

## Observed results (T = 10 eV, r/a = 0.5)

Full operator, 8,000 ions per point (run length max(8/nuhat, 8 tau_PS, 15 ms)):

| nu*_i | chi measured (m^2/s) | chi Chang-Hinton (m^2/s) | ratio |
|---|---|---|---|
| 0.03 | 9.82e-5 +- 0.23e-5 | 6.01e-5 | 1.63 +- 0.04 |
| 0.1 | 2.72e-4 +- 0.08e-4 | 1.76e-4 | 1.55 +- 0.05 |
| 0.3 | 6.25e-4 +- 0.21e-4 | 4.31e-4 | 1.45 +- 0.05 |
| 1 | 1.33e-3 +- 0.05e-3 | 1.02e-3 | 1.30 +- 0.04 |
| 3.16 | 2.65e-3 +- 0.09e-3 | 2.04e-3 | 1.30 +- 0.05 |
| 10 | 4.37e-3 +- 0.17e-3 | 3.76e-3 | 1.16 +- 0.05 |
| 31.6 | 5.11e-3 +- 0.15e-3 | 7.76e-3 | 0.66 +- 0.02 |
| 100 | 3.79e-3 +- 0.10e-3 | 2.01e-2 | 0.19 +- 0.005 |

Pitch-angle only, same Maxwellian population, each ion keeps its speed and scatters at nu_D(x) (6,000 ions):

| nu*_i | chi (m^2/s) | ratio to CH |
|---|---|---|
| 0.1 | 2.09e-4 +- 0.12e-4 | 1.19 +- 0.07 |
| 1 | 8.30e-4 +- 0.38e-4 | 0.81 +- 0.04 |
| 10 | 3.72e-3 +- 0.20e-3 | 0.99 +- 0.05 |
| 100 | 1.67e-2 +- 0.08e-2 | 0.83 +- 0.04 |

Particle diffusion, with and without energy scattering:

| nu*_i | D full (m^2/s) | D pitch-only (m^2/s) | full / pitch | old Module 11 monoenergetic D at nu*_old = nu*_i / 1.2 |
|---|---|---|---|---|
| 0.1 | 1.05e-4 +- 0.02e-4 | 0.86e-4 +- 0.02e-4 | 1.23 | 1.12e-4 (nu*_old 0.1) |
| 1 | 5.84e-4 +- 0.14e-4 | 4.87e-4 +- 0.15e-4 | 1.20 | 4.93e-4 (nu*_old 1) |
| 10 | 1.87e-3 +- 0.04e-3 | 1.61e-3 +- 0.04e-3 | 1.16 | 1.15e-3 (nu*_old 10) |
| 100 | 1.03e-2 +- 0.02e-2 | 0.74e-2 +- 0.02e-2 | 1.40 | 1.05e-2 (nu*_old 100) |

Other observations:
- The cross coefficient L_h1 (Cov of X_g and r) was negative at every point, for example -2.3e-4 m^2/s at nu* = 1 and -8.5e-4 at nu* = 100 (full operator).
- chi rose with nu* up to 31.6 and then fell: 5.1e-3 at nu* = 31.6 and 3.8e-3 at nu* = 100. The pitch-only chi kept rising (1.67e-2 at nu* = 100).
- A Maxwellian average of the Module 11 monoenergetic banana formula (gray dashed line in fig 5) gives a banana coefficient of 1.33 in units of sqrt(eps) rho_theta^2 / tau_i, against 1.18 for Chang-Hinton as nu* -> 0 on this surface (0.66 + 1.88 sqrt(eps) - 1.54 eps = 1.155, times 1.0226).
- Compute: about 17 CPU minutes for the 12 transport runs on 2 cores.

## Interpretation

Energy scattering makes ions spread out faster. With everything else fixed, D goes up by 16 to 23% from banana to plateau and by 40% at nu* = 100. In the banana and plateau regimes, chi goes up by 30 to 60%. This is what you would expect if a change in speed also helps detrap ions and breaks up their orbit correlations, on top of what pitch scattering does.

At low collisionality, the measured chi is 1.3 to 1.6 times Chang-Hinton. The pitch-only run at nu* = 0.1 (1.19) is close to the 1.13 ratio of the Maxwellian-averaged banana estimate to the formula's nu* -> 0 limit. So most of the remaining gap comes from adding energy scattering to a test-particle model. Chang-Hinton is built on the linearized like-particle operator. That operator conserves momentum and energy, and an ion-ion collision moves both partners. This model has neither feature: it scatters one ion off a fixed Maxwellian, so it gives an ion particle flux that real like-particle collisions would cancel. An overestimate of a few tens of percent is a reasonable size for that kind of missing physics, but I have not proved that is the cause.

The high-collisionality drop is the clearest effect of the missing conservation. In the Pfirsch-Schluter regime, the radial step comes from a slow parallel random walk around the surface (tau_PS is many collision times). With energy scattering, an ion's x^2 - 5/2 weight changes sign many times during one such correlation time, so the heat-weighted displacement averages out. The pitch-only runs, where the weight cannot change, stay within 1 to 19% of Chang-Hinton across the scan. In a real plasma, energy is conserved in like-particle collisions, and a local temperature bump cannot simply leak into a fixed background. That is why the true PS heat flux, set by parallel heat conduction, stays finite. So above nu* of about 20, the test-particle chi should not be read as the neoclassical value.

The plateau looks more like a slow roll-off than a flat region in both D and chi. Module 11 found the same thing at this aspect ratio, because the banana and PS crossings are only about a decade apart.

## Limits

- Test-particle operator: no momentum or energy conservation, no field-particle part, a fixed uniform background. That is the main reason this is not a full neoclassical calculation. Comparison to Chang-Hinton is a check, not a validation.
- Only one surface (r/a = 0.5), one temperature (10 eV), no radial electric field. The T = 10 eV choice keeps orbits local but does not test finite-orbit-width effects at reactor-like rho*.
- Chang-Hinton coefficients come from a code implementation, not the original paper text, and the surface averages use a simple volume weight.
- The D and chi errors are particle-sampling errors only. The lag-window effect is 4 to 8% and is listed separately above.
- The operator's small low-energy shape bias at nuhat dt = 0.02 (KS distance 0.004) is not corrected.
- nu* = 0.01 and nu* = 300 were not run (too expensive within the time limit), so the banana and PS asymptotes are approached but not reached.

## Files

- src/heat.py (operator, Chang-Hinton formula, transport run), src/validate_heat.py, src/scan_heat.py, src/msd.py (multiple-origin estimator), src/theory_heat.py (Maxwellian-averaged reference lines), src/make_figs_heat.py; the Module 11 files collide.py, orbits.py and theory.py are reused unchanged.
- out_heat/fig4_energy_relaxation.png, fig5_chi_vs_nustar.png, fig6_D_full_vs_pitch.png, results_heat.json, validation_heat.json; runs_heat/*.json per run (raw particle arrays not uploaded).
- Reproduce: cd src; python3 validate_heat.py ../out_heat; python3 scan_heat.py NUSTAR 8000 0.01 full (and 6000 0.01 pitch) for each point; python3 make_figs_heat.py.
