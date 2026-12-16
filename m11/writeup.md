# Module 11: Collisions and neoclassical transport

## Question

In Module 3, guiding-center ions in a tokamak stay on fixed drift orbits forever: passing ions circle their flux surface and trapped ions trace bananas, and the toroidal canonical momentum P_phi pins each orbit in place. Collisions break that. Each small kick to the pitch angle moves an ion onto a slightly different orbit, and the orbit width becomes a random-walk step across the flux surfaces. How fast do ions diffuse radially this way, and how does the diffusion coefficient D change as the collision rate goes from rare (banana regime) through intermediate (plateau) to frequent (Pfirsch-Schluter)?

## Method

**Field and pusher.** The Module 3 analytic circular tokamak: R0 = 1.7 m, a = 0.5 m, B0 = 2 T, q(r) = 1 + 2 (r/a)^2 (q = 1 on axis, 3 at the edge). Note that the Module 3 "medium" device used q_a = 4; this module uses q from 1 to 3 as specified. The Module 3 drift-kinetic guiding-center equations (gc_rhs, RK4) are reused unchanged.

**Collisions.** After every RK4 step, each ion gets one Lorentz (pure pitch-angle scattering) kick, the Monte Carlo operator of Boozer and Kuo-Petravic (1981):

lambda -> lambda (1 - nu dt) + s sqrt((1 - lambda^2) nu dt), with s = +1 or -1 at random and lambda = v_par / v.

The speed v is held fixed, and v_par and the magnetic moment mu are rebuilt from the new lambda at the same position, so the kick conserves energy by construction. Values past |lambda| = 1 are reflected. The step is dt = min(5e-7 s x (v_1keV / v), 0.05 / nu).

**Collisionality.** nu* = nu q R0 / (eps^1.5 v), evaluated on the launch surface r = 0.25 m (r/a = 0.5): eps = 0.147, q = 1.5, eps^-1.5 = 17.7.

**Study.** For each nu*, 2,000 deuterons start on r = 0.25 m with uniform poloidal angle and isotropic pitch. Run length T = max(5/nu, 12 tau_PS, 1.5 ms x v_1keV / v), where tau_PS = 3 nu (qR/v)^2 is the time to diffuse along one connection length. The radial coordinate is the canonical radius r*, the minor radius of psi* = psi - m v_par R b_phi / e. r* is exactly constant on a collisionless orbit, so only collisions move it. D is half the slope of Var(r*(t) - r*(0)) from a straight-line fit over the last two thirds of each run; the error is a bootstrap over ions (200 resamples). D was also fit from the geometric radius r as a cross-check.

Two energies were run: 1 keV (rho/a = 6.5e-3, rho = m v / (e B0) = 3.2 mm) for nu* = 0.01 to 316, and 10 eV (rho/a = 6.5e-4) for nu* = 0.0316 to 316. At fixed nu*, D / D_plateau is independent of energy in the small-orbit (local) limit, so the 10 eV set checks whether finite orbit width matters.

**Theory for comparison** (monoenergetic Lorentz operator, large aspect ratio, derived for this module; see theory.py):

- banana: D_b = f_t nu q^2 rho^2 / (3 eps^2), with the effective trapped fraction f_t = 0.519 computed on this surface (1.46 sqrt(eps) would give 0.560). This is about 0.45 nu q^2 rho^2 / eps^1.5.
- plateau: D_p = pi q v rho^2 / (16 R0) = 0.560 m^2/s at 1 keV.
- Pfirsch-Schluter: D_PS = (2/3) nu q^2 rho^2.

With these coefficients the banana line meets the plateau at nu* = 0.44, and the plateau meets the PS line at nu* = 5.2, not at the nominal 1 and eps^-1.5 = 17.7.

## Validation

1. **Operator alone, no field motion** (20,000 markers, lambda0 = 0.8, nu dt = 0.01, 5 collision times). <lambda>(t) stayed within 2 standard errors of lambda0 exp(-nu t) at 98.6% of the 500 sample times (largest deviation 2.1 s.e.). <lambda^2>(t) stayed within 2 s.e. of 1/3 + (lambda0^2 - 1/3) exp(-3 nu t) at 99.8% of times (largest 2.0 s.e.), and averaged 0.3335 over nu t > 3, against 1/3, with a per-sample standard error of 0.0021.
2. **Energy.** 1,000 kicks (nu dt = 0.05) on 5,000 ions spread over the real tokamak field changed the energy by at most 6.7e-16 (relative), which is round-off. In the transport runs the saved energy error is also at most 6.7e-16, but that is partly by construction: each kick rebuilds v_par and mu from the fixed speed, so it also resets any small RK4 energy drift.
3. **Collisionless drift of r*.** In a quick check with collisions off (500 ions, 5 ms, dt = 5e-7 s), the rms change of r* was 1.8e-7 m, far below the 4.8 cm collisional spread in the slowest run.

## Observed results

D / D_plateau, canonical radius r*, plus or minus one bootstrap standard error:

| nu* | 1 keV | 10 eV | banana theory | PS theory |
|---|---|---|---|---|
| 0.01 | 0.026 +- 0.002 | not run | 0.023 | 0.002 |
| 0.0316 | 0.072 +- 0.005 | 0.068 +- 0.004 | 0.073 | 0.006 |
| 0.1 | 0.220 +- 0.014 | 0.200 +- 0.013 | 0.230 | 0.019 |
| 0.316 | 0.486 +- 0.033 | 0.485 +- 0.035 | 0.726 | 0.061 |
| 1 | 0.903 +- 0.060 | 0.881 +- 0.054 | 2.30 | 0.19 |
| 3.16 | 1.46 +- 0.09 | 1.33 +- 0.07 | 7.26 | 0.61 |
| 10 | 2.37 +- 0.14 | 2.05 +- 0.12 | 23.0 | 1.91 |
| 31.6 | 9.38 +- 0.44 | 6.64 +- 0.32 | 72.6 | 6.05 |
| 100 | 27.0 +- 0.8 | 18.8 +- 0.8 | 230 | 19.1 |
| 316 | 47.7 +- 2.3 | 63.9 +- 2.5 | 726 | 60.5 |

- D from geometric r agreed with D from r* to within 9% at every point (largest relative gap at 10 eV, nu* = 0.0316, about 1.4 standard errors).
- Banana side: measured over banana theory was 1.13, 0.99, 0.96 (1 keV, nu* = 0.01, 0.0316, 0.1) and 0.94, 0.87 (10 eV, nu* = 0.0316, 0.1).
- PS side, 10 eV: measured over PS theory was 1.10, 0.98, 1.06 at nu* = 31.6, 100, 316.
- Local log-log slope of D versus nu*: 0.85 to 0.93 for nu* <= 0.1, a minimum of 0.37 (10 eV) and 0.42 (1 keV) at nu* = 3.16, and 0.96 to 1.06 for nu* >= 31.6 at 10 eV.
- The slope falls through 0.5 at nu* = 0.71 (10 eV) or 0.83 (1 keV), and rises back through 0.5 at nu* = 5.0 (10 eV) or 4.0 (1 keV).
- At 1 keV the rms spread of r* by the end of the run was 4.8 cm at nu* = 0.01 and 49 cm at nu* = 316, where some ions reached r = 2.3 m (outside the plasma; the analytic field keeps going). At 10 eV the end spread was 0.4 to 1.8 cm for nu* <= 100 and 5.9 cm at nu* = 316.
- Compute: about 1,000 CPU-seconds for all 19 transport runs.

## Interpretation

The three regimes show up clearly. At low collisionality D grows nearly in proportion to nu and sits on the banana prediction nu q^2 rho^2 / eps^1.5 to within about 13% (most points within one or two error bars). In the middle the curve flattens to a slope near 0.4, and at high collisionality it straightens back to slope about 1 and lands on the Pfirsch-Schluter value (2/3) nu q^2 rho^2 to within 10% in the small-orbit runs.

Where the slope changes: the knees sit at nu* of roughly 0.7 to 0.8 and 4 to 5. The textbook markers are nu* = 1 and eps^-1.5 = 17.7. The lower knee agrees with nu* about 1 within the factor-of-order-one spirit of that estimate, and lines up even better with 0.44, where my banana and plateau formulas actually cross. The upper knee comes in near 5, a factor of about 3.5 below eps^-1.5, which matches where the plateau and PS formulas cross once their numeric prefactors (pi/16 and 2/3) are kept, 5.2. So the "eps^-1.5" boundary is right in scaling but its coefficient matters at this aspect ratio.

The plateau is not flat. With eps = 0.15 the banana-plateau and plateau-PS crossings are only about a decade apart (0.44 to 5.2), so there is no room for a true flat stretch; the measured D passes through D_p near nu* = 1 to 3 and keeps rising slowly. A real flat plateau needs a much smaller eps.

Finite orbit width matters at high collisionality for 1 keV ions here. In the PS regime the radial step per correlation time is about 1.5 nu q^2 rho R / v, which at nu* = 316 is around 13 cm, a quarter of the minor radius. The 1 keV points at nu* = 31.6 and 100 come out 40 to 55% above the local PS value, and at 316 they fall below it, because the ions spread over a large part of the plasma (where q and eps differ) and beyond. Cutting rho by 10 at the same nu* (the 10 eV runs) removes the problem and puts the points back on the theory line. In the banana regime the two energies agree within errors, so the low-nu* results are local.

This is particle-like diffusion of monoenergetic test ions from pitch-angle scattering only. It is not the ion heat diffusivity: that needs energy scattering, a Maxwellian average, and momentum-conserving like-particle collisions (Chang-Hinton, Hinton-Hazeltine), none of which are in this model.

## Limitations

- Lorentz operator only: no energy scattering or slowing down, no momentum conservation, monoenergetic ions. The optional full test-particle operator and Chang-Hinton comparison were not done.
- No radial electric field, no finite-Larmor-radius effects beyond guiding-center drifts, no classical (gyro-step) diffusion, and an infinitely extended analytic field (no wall, no losses).
- One surface (r/a = 0.5, eps = 0.147). The theory lines are leading-order in eps, so O(eps) differences from theory are expected.
- D comes from a linear fit over the last two thirds of each run; the first saved point of each run is the fit-free transient. Bootstrap errors capture particle-sampling noise only, not fit-window choice.
- The theory coefficients (f_t / 3, pi/16, 2/3) are my own derivations for this monoenergetic Lorentz case and should be checked against a reference such as Helander and Sigmar.
- At 1 keV the high-nu* points are not local and should not be read as the PS coefficient.

## Files

- src/collide.py (operator, coupled pusher, D fit), src/validate.py, src/scan.py, src/theory.py, src/make_figs.py, src/orbits.py (Module 3, unchanged)
- out/fig1_operator_validation.png, out/fig2_variance_growth.png, out/fig3_D_vs_nustar.png, out/results.json, out/validation.json, out/scan_table.txt
- runs/nustar_*.json (per-run parameters and fits); raw trajectories in runs/*.npz (not uploaded)

Reproduce: cd src; python3 validate.py ../out; for x in 0.01 0.0316 0.1 0.316 1 3.16 10 31.6 100 316; do python3 scan.py $x 2000; done; the same with a third argument 0.01 for 10 eV; python3 make_figs.py.

---

## Part B: full test-particle operator and the ion heat diffusivity

### Question

Part A scattered only the pitch angle, so every ion kept its energy and the result was a particle-like D for one speed. Ion heat transport needs ions that trade energy with the background plasma and a Maxwellian mix of speeds. Can the Monte Carlo operator be extended so that a population relaxes to the right Maxwellian, and what ion heat diffusivity chi_i does the Module 3 pusher then give in the banana regime, compared with Chang-Hinton (1982) and Hinton-Hazeltine (1976)?

### Method

**Operator.** Test deuterons collide with a fixed Maxwellian deuteron background at T = 1 keV (same mass, uniform in space). With x = v / v_T, v_T = sqrt(2T/m), G(x) the Chandrasekhar function and nu_hat = n e^4 lnL / (4 pi eps0^2 m^2 v_T^3) (Helander and Sigmar notation), each step applies two independent random-sign kicks:

- pitch angle: lambda -> lambda (1 - nu_D dt) + s1 sqrt((1 - lambda^2) nu_D dt), with nu_D = nu_hat [erf(x) - G(x)] / x^3 (now speed dependent);
- energy (Boozer and Kuo-Petravic 1981 form): E -> E - 2 nu_E dt [E - (3/2 + d ln nu_E / d ln E) T] + s2 2 sqrt(T E nu_E dt), with nu_E = 2 nu_hat G(x) / x, reflected at E = 0.

The energy diffusion coefficient comes from the parallel velocity diffusion, <dE^2>/dt = 4 E^2 nu_par with nu_par = 2 nu_hat G / x^3, and the drift is fixed by requiring zero energy flux for a Maxwellian, A = dD/dE + D (1/(2E) - 1/T), which reduces to A = 2 T nu_hat [erf'(x) - 2 x G(x)]. This is algebraically the same as the Boozer and Kuo-Petravic kick above. My first version instead built the drift from a remembered slowing-down rate nu_s = 4 nu_hat G / x; it relaxed to a mean energy of 0.80 T, not 1.5 T, so it was wrong and was replaced. There is no momentum-restoring term, so this is a test-particle operator, not the full linearized like-particle operator.

**Pusher.** The Module 3 guiding-center equations were ported line by line into a numba kernel (one RK4 step, then one kick, per ion). On 50 random points the numba right-hand side matched Module 3 gc_rhs exactly (largest relative difference 0). Step dt = 2.5e-7 s (half of Part A, because the Maxwellian tail moves faster).

**Conventions** (all comparisons use these; other papers differ by factors of sqrt(2)):

- nu_ii = 1/tau_i (Braginskii, NRL formulary) = 0.532 nu_hat (computed 0.5307 from the NRL numeric formula, 0.5319 analytic).
- nu*_i = nu_ii q R0 / (eps^1.5 v_T) on r = 0.25 m (eps = 0.147, q = 1.5).
- rho_theta = q rho_T / eps with rho_T = v_T m / (e B0) = 3.2 mm.
- Results are quoted as chi_i / (eps^1/2 rho_theta^2 nu_ii), which is directly the K2 coefficient of the formulas below.

**Formulas compared.**

- Hinton-Hazeltine banana estimate, lowest order in eps: chi_i = 0.66 eps^1/2 rho_theta^2 nu_ii (K2 = 0.66).
- Chang-Hinton 1982, pure plasma (impurity parameter alpha = 0) and no Shafranov-shift factor (the surfaces here are concentric), in the form commonly quoted: K2 = (0.66 + 1.88 sqrt(eps) - 1.54 eps) / (1 + 1.03 sqrt(nu*_i) + 0.31 nu*_i) + 0.58 nu*_i eps / (1 + 0.74 nu*_i eps^1.5). I could not open the original paper in this session, so this transcription is not checked against it. At eps = 0.147 it gives K2 = 0.975, 0.859, 0.722 at nu*_i = 0.03, 0.1, 0.3. The second term is under 0.03 at these points.
- My own test-particle banana estimate: the Part A coefficient D_b(v) = f_t nu_D(v) q^2 rho(v)^2 / (3 eps^2) averaged over a Maxwellian with frozen energies and weight (x^2 - 3/2)(x^2 - 5/2). This gives K2 = 0.729.

**Heat diffusivity estimator.** Each run launches N ions on r = 0.25 m with Maxwellian energies, isotropic pitch and uniform poloidal angle. For a background with a temperature gradient at fixed density, the driving weight of an ion is S = x^2 - 3/2 and the heat it carries (relative to the convective 5/2 T) is A = x^2 - 5/2. Along each ion's path I sum X_S = sum S dr and X_A = sum A dr over the 400 saved intervals (x^2 taken at the interval midpoint), and take chi = (1/2) d<X_A X_S>/dt from a straight-line fit over the last two thirds of the run. With frozen energies this reduces to <D(v)(x^2 - 3/2)(x^2 - 5/2)>, the same weighting as the estimate above. Errors are a bootstrap over ions (200 resamples). Run length was 5/nu_hat (nu*_i = 0.03, N = 10,000) or 6/nu_hat (nu*_i = 0.1 and 0.3, N = 20,000). A pitch-angle-only control (energy frozen, nu_D(v) kept) was run at nu*_i = 0.1 with N = 8,000 for 4/nu_hat.

Two versions of dr were computed: the canonical radius r* (as in Part A) and the geometric radius r. The primary result uses r, for the reason given under Observed results.

### Validation

1. **Zero-flux identity.** On 2,000 energies from 0.01 T to 12 T, the coded drift A matched dD/dE + D (1/(2E) - 1/T) to a largest difference of 5.1e-6 of max |A| (finite-difference error).
2. **Relaxation, operator only** (100,000 ions, lambda0 = 0.8, nu_hat dt = 0.002, to t = 30/nu_hat; fig4):
   - Start at E = 4 T: mean energy stayed within 1% of 1.5 T after t = 15.8/nu_hat; averaged 1.507 T over t >= 20/nu_hat (single-sample standard error 0.004 T); final variance 1.505 T^2 (Maxwellian 1.5); Kolmogorov-Smirnov test against the Maxwellian energy distribution p = 0.093; chi-square on 30 equal-probability bins 29.4 for 29 degrees of freedom (p = 0.44).
   - Start at E = 0.2 T: within 1% of 1.5 T after t = 10.8/nu_hat; averaged 1.500 T over t >= 20/nu_hat; final variance 1.501 T^2; KS p = 0.71; chi-square 40.6 for 29 (p = 0.075).
   - Final <lambda^2> = 0.3348 and 0.3342 (1/3 expected; standard error about 0.001). With a 10 times smaller step from a Maxwellian start (nu_hat dt = 0.001, to 5/nu_hat), <lambda^2> = 0.3322 +- 0.0009 and mean energy 1.4988 +- 0.0039 T. An earlier test with nu_hat dt = 0.01 gave <lambda^2> = 0.336 and failed the shape tests (KS p = 0.05, chi-square p = 0.0005), so the large step is biased for slow ions; the transport runs use nu_hat dt = 1e-4 to 1e-3.
3. **Population in the transport runs.** The mean of E/T at the end of the three full runs was 1.501, 1.506 and 1.490 (1.5 expected), so the background holds the population thermal while it drifts.

### Observed results

chi_i / (eps^1/2 rho_theta^2 nu_ii), plus or minus one bootstrap standard error:

| nu*_i | measured (r, primary) | measured (r, left-point weights) | measured (r*) | Chang-Hinton | HH banana | test-particle banana |
|---|---|---|---|---|---|---|
| 0.03 | 1.04 +- 0.05 | 1.15 +- 0.06 | 1.20 +- 0.05 | 0.975 | 0.66 | 0.729 |
| 0.1 | 0.92 +- 0.04 | 0.95 +- 0.04 | 1.09 +- 0.03 | 0.859 | 0.66 | 0.729 |
| 0.3 | 0.76 +- 0.04 | 0.76 +- 0.04 | 0.97 +- 0.03 | 0.722 | 0.66 | 0.729 |
| 0.1, pitch only | 0.63 +- 0.07 | 0.63 | 0.67 | | | 0.729 |

- In SI units the primary values are chi_i = 0.089 +- 0.005, 0.26 +- 0.01 and 0.65 +- 0.04 m^2/s at nu*_i = 0.03, 0.1, 0.3 (nu_ii = 205, 685, 2054 /s).
- Measured over Chang-Hinton: 1.06, 1.07, 1.05. Measured over the HH banana value: 1.57, 1.39, 1.15. Measured over my test-particle banana estimate: 1.42, 1.26, 1.04.
- Pitch-angle-only control at nu*_i = 0.1: 0.63 +- 0.07, which is 0.87 of the frozen-energy estimate (0.729), within 1.4 standard errors. Adding energy scattering at the same nu*_i raised the measured value to 0.92.
- The r* estimator is 15 to 27% above the r estimator at every point, and r*-based particle diffusion is 8 to 19% above r-based (0.66 vs 0.61, 0.58 vs 0.50, 0.49 vs 0.41). The local slope of the r* variance was still falling over the fit window (at nu*_i = 0.1, from 0.77 in the first sixth to 0.55 in the last sixth, same units), while the r-based chi slope stayed between 0.91 and 1.00.
- The r estimator gave nearly the same answer with midpoint or left-point energy weights (within 4% at nu*_i = 0.1 and 0.3, 11% at 0.03); the r* estimator changed by 16 to 26% between the two.
- rms radial spread at the end: 4.1 to 4.3 cm; largest radius reached 0.47 m (inside a = 0.5 m).
- Compute for Part B: roughly 20 CPU-minutes, including one 0.1 run that was repeated after the r estimator was added.

### Interpretation

The operator does what a like-species test-particle operator should: from either a hot or a cold start, the population settles to a mean energy of 1.5 T with the Maxwellian shape in the tail, and pitch stays isotropic.

The geometric-radius estimator is the one to trust. r does not jump when an ion is kicked, but r* does, because r* includes m v_par R / e and the energy kick changes v_par. Those jumps are correlated with the energy change in the same kick, so a product of energy weights and r* steps depends on where in the step the weight is evaluated (the left and midpoint answers disagree by up to 26%). The r-based sums barely depend on that choice. The r* particle diffusion also looks unconverged: r* - r depends on energy, which decorrelates only on the slow energy-scattering time of the hot ions (several 1/nu_hat), about as long as the runs.

With that estimator, the measured chi_i lands 5 to 7% above Chang-Hinton at all three collisionalities and follows its decrease with nu*_i. It is 15 to 57% above the simple Hinton-Hazeltine banana value of 0.66, and the gap shrinks as nu*_i rises, a trend the constant HH value cannot show. Most of Chang-Hinton's increase over 0.66 at this radius is its finite-aspect-ratio term 1.88 sqrt(eps) - 1.54 eps = 0.49, so the simulation is seeing finite-eps physics the lowest-order formula leaves out.

The agreement with Chang-Hinton should not be over-read. This operator does not conserve momentum, while Chang-Hinton and Hinton-Hazeltine are derived with momentum-conserving like-particle collisions, and the estimator spread is 10 to 20%. The control run points to energy scattering adding about 45% to chi_i at nu*_i = 0.1, which is larger than I expected from the usual statement that pitch-angle scattering dominates banana-regime transport. Part of it may come from slow ions, which are far more collisional than thermal ones (nu* scales roughly as x^-4) and contribute through energy changes that move them between regimes. I have not separated these pieces. The fair summary is that a test-particle Monte Carlo with this pusher reproduces the size and the nu*_i trend of the Chang-Hinton chi_i to within about 10%. Whether that agreement survives adding momentum conservation is open.

### What is missing

- Momentum conservation (a momentum-restoring term or a delta-f field-particle correction) is not included, so this is not a full like-particle chi_i.
- Only three nu*_i values, all at r/a = 0.5 and T = 1 keV, and no nu*_i < 0.03, so the deep banana limit is extrapolated.
- The Chang-Hinton transcription was not checked against the 1982 paper in this session, and the nu*_i and nu_ii conventions (Braginskii tau_i, v_T = sqrt(2T/m)) can differ by sqrt(2) between references. A sqrt(2) change in nu_ii would shift every measured K2 by that factor.
- Run lengths (5 to 6/nu_hat) are comparable to the hot-ion energy decorrelation time. The r estimator looked steady over the fit window, but longer runs would tighten this.
- Background fixed and uniform; no radial electric field; no finite-orbit-width (nonlocal) correction; the background does not respond to the test ions.

### Files (Part B)

- src/fullop.py (operator, numba pusher, normalizations), src/validate_full.py, src/chi_scan.py, src/theory_chi.py, src/make_figs_b.py
- out/fig4_energy_relaxation.png, out/fig5_chi_vs_nustar.png, out/results_v2.json (results.json plus a part_b block), out/validation_full.json
- runs_b/chi_*.json (per-run parameters and all estimators); runs_b/chi_0.1_rstar_only_v1.json is the first 0.1 run, from before the r estimator was added

Reproduce: cd src; python3 validate_full.py ../out; python3 chi_scan.py 0.03 10000 5; python3 chi_scan.py 0.1 20000 6; python3 chi_scan.py 0.3 20000 6; python3 chi_scan.py 0.1 8000 4 1; python3 make_figs_b.py.
