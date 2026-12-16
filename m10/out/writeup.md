# Module 10: Alpha particles in my own designs

## Question

How many 3.5 MeV fusion alphas are lost promptly (on their first orbit) from my TokaMaker SPARC-target design v32, compared with the Module 2 ITER-like equilibrium?

| | SPARC-target v32 (TokaMaker) | ITER-like (Module 2 solver) |
|---|---|---|
| R0, a | 1.80 m, 0.60 m (achieved geometric values) | 6.2 m, 2.0 m |
| B at magnetic axis | 12.05 T (vacuum F = 12.2 T x 1.85 m) | 5.25 T |
| Ip | 8.7 MA | 15 MA |
| kappa, delta | 1.88, 0.51 (diverted, two X-points) | 1.7, +0.33 (fixed Miller boundary) |
| q95 | 3.60 | 2.73 |
| Wall | vacuum-vessel inner surface from the design | none in Module 2 |

## Method

1. **Equilibrium.** I reinstalled TokaMaker the way `m1/INSTALL.md` describes (`pip install OpenFUSIONToolkit==26.9 triangle`) and reran `byot.py`'s tuning on `my_tokamak_sparc_v32.json`. It reproduced the stored result exactly (Ip 8.700 MA, kappa 1.879, delta 0.512, q95 3.604, beta_p 0.999, li 0.863). `export_v32.py` then sampled TokaMaker's own psi and B interpolators on a 0.45 cm grid inside the vessel. It also saved F(psi), p(psi), q(psi), the LCFS, the X-points and the vessel wall to `sparc_v32_tokamaker.npz`, so nobody has to rerun TokaMaker. TokaMaker uses the same sign convention as my Module 3 field class (B_R = -dpsi/dZ / R, B_Z = dpsi/dR / R), so the only change I needed was to shift psi to zero at the LCFS.
2. **Field.** The Module 3 `ShapedField` class (a bicubic spline of psi plus a spline of F) was fitted on 1.8 cm knots. For ITER I reused the Module 2 delta = +0.33 equilibrium unchanged.
3. **Birth ensemble.** I used 10 birth surfaces (psiN 0.05, 0.1, 0.2, ..., 0.9). Each surface had 16 poloidal positions times 24 pitches spaced evenly in v_par/v from -1 to 1 (an isotropic distribution). Each poloidal position was weighted by its volume element R dl / |grad psi|. On top of that, each surface got 48 extra pitches at the outboard midplane. That makes 4320 alphas per machine.
4. **Orbits.** I used the Module 3 guiding-center equations (B* form) with RK4. The steps were 4 ns for SPARC (about 5 cm of travel per step) and 20 ns for ITER. The runs lasted 40 us (SPARC) and 80 us (ITER), which is several bounce times. An alpha counts as **promptly lost** the first time its guiding center reaches psiN >= 1 or goes above or below the LCFS's top or bottom (this catches the private-flux region past the X-points). For SPARC I kept following alphas after they crossed the LCFS, until they either hit the vessel wall or the run ended.
5. **Full orbits.** For the Boris sample, I took outboard-midplane births at psiN 0.3, 0.6 and 0.8, with 24 pitches times 3 random gyrophases (216 particles per machine). Each particle was placed so its first-order guiding center sat on the birth point. The time step was 0.1 / (largest gyrofrequency in the machine), and the runs were 40 us (SPARC) and 80 us (ITER) long.
6. **Weighting.** I assumed the birth rate per unit volume is S proportional to (1 - psiN)^2 (peaked) and integrated it against dV/dpsiN, which I got from the traced flux surfaces. Between birth surfaces the loss fraction was interpolated linearly. Outside 0.05 to 0.9 it was held flat. Only 0.2% of the peaked-profile births fall past psiN 0.9. For a flat profile it is 15 to 16%, so the flat-profile totals depend a lot on that edge assumption.

## Validation

| Check | SPARC v32 | ITER-like |
|---|---|---|
| q95 from field-line tracing vs solver value | 3.6032 vs 3.6041 | 2.72584 vs 2.72584 |
| q at psiN 0.5 from field-line tracing vs solver | 1.8519 vs 1.852 (TokaMaker get_q) | 1.267 (traced) |
| Spline B_pol vs TokaMaker's own B inside LCFS | 0.21% rms, 0.064 T max | (Module 2 field) |
| Guiding-center energy, worst particle | 8.7e-5 relative | 3.0e-5 relative |
| Guiding-center P_phi, worst particle | 1.7e-4 of Q psi_axis | 8.4e-6 of Q psi_axis |
| Halved time step (480 midplane alphas): changed verdicts | 0 of 480 | 0 of 480 |
| Confined alphas that finished at least one full bounce or transit | 99.1% | 99.8% |
| Loss times: median, 99th percentile | 2.1 us, 9.0 us (run 40 us) | 8.8 us, 31 us (run 80 us) |
| Boris energy, worst particle | 1.4e-13 relative | 1.1e-13 relative |
| Full orbit vs guiding center, same particle, same lost/confined verdict | 100%, 96%, 92% at psiN 0.3, 0.6, 0.8 | 100%, 100%, 96% |

**Comparison with theory.** I made a simple banana estimate for the outboard midplane. Conservation of P_phi says the two legs of a banana differ in flux by 2 m R |v_par| / Q. A trapped alpha is lost if its outward leg lands at psiN >= 1. This predicts midplane loss fractions of 0.7, 9.5, 18.2 and 26.6% for SPARC at psiN 0.6, 0.7, 0.8 and 0.9. The guiding-center runs gave 2.1, 12.5, 20.8 and 43.8%. For ITER the estimate gives 2.1 and 18.4% at psiN 0.8 and 0.9, against 2.1 and 18.8% from the runs. The cruder width scale q rho_alpha / sqrt(eps) first reaches the outboard distance to the LCFS at psiN about 0.6 in SPARC (0.115 m vs 0.119 m) and about 0.8 in ITER (0.237 m vs 0.222 m). Those are exactly the surfaces where losses first appear in the runs.

## Observed results

Prompt-loss fraction (guiding center, crossing the LCFS, volume-averaged over each birth surface, all pitches):

| birth psiN | 0.05 to 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|
| SPARC v32 | 0% (0 of 384 per surface) | 0.9 +/- 0.5% | 6.6 +/- 1.4% | 20.0 +/- 2.3% | 59.9 +/- 2.9% |
| SPARC v32, reaching the vessel wall within 40 us | 0% | 0% | 0% | 2.7% | 14.9% |
| ITER-like | 0% (0 of 384 per surface, up to psiN 0.7) | 0% | 0% | 0.8 +/- 0.5% | 17.6 +/- 2.2% |

Profile-weighted totals, peaked birth profile (1 - psiN)^2:

- SPARC v32: **0.91%** of alphas cross the LCFS on their first orbit, and 0.13% reach the vessel wall within 40 us.
- ITER-like: **0.13%** cross the LCFS.
- With a flat birth profile (edge-sensitive, see Method step 6): SPARC 15.6% (wall 3.4%), ITER 4.1%.

Full orbit vs guiding center at the outboard midplane (fraction crossing the LCFS): SPARC psiN 0.6: 8.3% full orbit vs 4.2% guiding center. SPARC psiN 0.8: 29.2% vs 20.8%. ITER psiN 0.8: 8.3% vs 4.2%. At psiN 0.3, and at ITER psiN 0.6, both methods gave 0%. All midplane-born alphas that were lost had the same sign of v_par (38 of 38 in SPARC, 10 of 10 in ITER).

## Interpretation

My SPARC-target design loses about 7 times more alphas promptly than the ITER-like case under the same assumed birth profile (0.91% vs 0.13%), but both numbers are small. In both machines, alphas born inside psiN 0.5 were never lost. The reason SPARC does worse is plasma current, not field strength. The banana width measured in normalized flux is 2 m R v |lambda| / (Q psi_axis). From the theory columns, that comes to about 0.69 per unit pitch in v32 and 0.33 in the ITER-like case. The high field makes the gyroradius small (2.6 cm vs 6 cm), but the plasma is also 3.4 times smaller in minor radius and carries 8.7 MA instead of 15 MA. Poloidal flux per amp of current is what holds an alpha's orbit in, and v32 has less of it relative to its size. Losses happen in the first few microseconds (about one bounce time), which is what "prompt" means. A loss shows up as a fat banana whose outer leg pokes through the outboard or upper edge (Figure 2).

The full-orbit runs suggest the guiding-center numbers near the edge are underestimates. Within about one gyroradius of the LCFS, the particle itself can cross even when its guiding center does not. In those samples the full-orbit loss came out 1.4 to 2 times the guiding-center loss, but each sample is only 72 particles. For SPARC, many alphas that cross the LCFS do not reach the vessel wall within 40 us, because the outboard gap is 12 cm. That means the LCFS number is an upper bound on what actually hits the wall in this axisymmetric picture.

## Limitations

- The field is axisymmetric: there is no toroidal field ripple, which drives important extra alpha losses in real SPARC and ITER. There are also no collisions or slowing down, no MHD or Alfven-eigenmode transport, and no radial electric field.
- Crossing the LCFS is treated as loss. The real first wall (limiters, divertor tiles) is not in either model. The SPARC "wall" is the design's vacuum-vessel inner surface, and the ITER-like case has no wall at all.
- The birth profile (1 - psiN)^2 is an assumption, not a computed fusion-rate profile. Losses are only sampled at 10 surfaces, and the flat-profile totals depend heavily on how losses are held flat past psiN 0.9.
- The TokaMaker mesh is coarse (15 cm plasma elements). The spline field matches TokaMaker's own B_pol to 0.2% rms, but it can only be as accurate as that solution. The ITER case is a fixed-boundary Module 2 solution with no X-point.
- Each machine's guiding-center run uses one 4320-alpha ensemble (standard errors are in the table). The full-orbit comparison is 216 particles per machine, so a 4% step there is a single pitch.

## Files

- `src/export_v32.py` reruns v32 in TokaMaker and exports `sparc_v32_tokamaker.npz` (psi(R,Z), B(R,Z) from TokaMaker, F, p, q, LCFS, X-points, vessel wall, coils).
- `src/build_fields.py` builds `eq_sparc_v32.npz` (the ShapedField format) and checks the spline field against TokaMaker.
- `src/alphas.py` holds the birth ensemble, guiding-center and Boris runs, and field-line q.
- `src/analyze.py` writes results.json and the figures. `field.py` and `orbits.py` are copied from Module 3, and `byot.py` from Module 1.
- Compute time: guiding center 349 s + 214 s, full orbit 196 s + 299 s, time-step check 57 s + 63 s, on 2 shared cores.
