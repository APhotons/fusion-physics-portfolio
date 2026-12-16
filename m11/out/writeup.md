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
