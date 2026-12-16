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

# Module 10b: full orbits for the totals, and toroidal-field ripple

This part answers two follow-up questions. First, what are the profile-weighted prompt-loss totals if every alpha is followed as a full Boris orbit instead of a guiding center? Second, how much does toroidal-field ripple from 18 discrete coils add to the loss over a longer time?

## New method

1. **Faster kernels.** I rewrote the field evaluation and both pushers in numba (`src/fastfield.py`). The spline is evaluated with the same B-spline coefficients scipy fitted. Against scipy, psi and its first and second derivatives agree to 1e-11 (SPARC) and 2e-10 (ITER) relative. The new guiding-center right-hand side agrees with the Module 3 `gc_rhs` to 1.5e-12 and 5.7e-12 relative with the ripple turned off.
2. **Births, sampled instead of placed on 10 surfaces.** Guiding-center birth points are drawn uniformly in volume (rejection sampling with weight R) inside the LCFS, with isotropic pitch (v_par/v uniform on -1 to 1), random gyrophase and random toroidal angle. The peaked profile S proportional to (1 - psiN)^2 enters as a weight on each alpha. The share of all peaked-profile births that lies in the sampled region comes from a separate 4 million point volume Monte Carlo. This replaces the old linear interpolation between surfaces and the "hold flat past psiN 0.9" assumption.
3. **Full-orbit totals.** SPARC: 2000 alphas born at psiN 0.4 or more, followed 40 us. ITER-like: 4000 alphas born at psiN 0.6 or more, followed 60 us. In Module 10, no alpha born inside psiN 0.5 (SPARC) or 0.7 (ITER) was lost, so the cuts leave margin. Each alpha is placed so its first-order guiding center sits on the birth point, then pushed with Boris at dt = 0.1 / (largest gyrofrequency): 0.109 ns (SPARC) and 0.259 ns (ITER). A full orbit is lost the first time the particle itself reaches psiN 1 or passes the LCFS's top or bottom. The same births were also run as guiding centers (4 ns and 20 ns RK4) so the two models can be compared alpha by alpha.
4. **Ripple model (exact formula).** I added a vacuum ripple field that is the gradient of a scalar potential:

   Phi(R, phi, Z) = (F_edge * delta0 / N) * (R / R_out)^N * sin(N phi)

   B_rip = grad Phi, so B_R = (F_edge * delta0 / R) (R / R_out)^N sin(N phi), B_phi = (F_edge * delta0 / R) (R / R_out)^N cos(N phi), B_Z = 0.

   N = 18 coils for both machines. R_out is the outboard-midplane LCFS radius (2.393 m for SPARC v32, 8.200 m for ITER-like). F_edge = R B_phi of the vacuum field (22.57 T m and 32.86 T m). The toroidal field becomes (F_edge / R)(1 + delta(R) cos N phi) with delta(R) = delta0 (R / R_out)^N, so the ripple amplitude is delta0 at the outboard edge. (R / R_out)^N sin(N phi) solves Laplace's equation exactly, so div B = 0 and curl B_rip = 0 by construction. The model has no Z dependence: real ripple also grows toward the top and bottom of the coils, which this form leaves out. I used delta0 = 0, 0.1%, 0.3% and 1%.
5. **Guiding center in 3D.** The drift-kinetic equations are the same B* form as Module 3, written for a field that depends on phi: grad|B| includes (1/R) d|B|/dphi, and curl b = (curl B)/|B| + (b x grad|B|)/|B| with curl B taken from the full Jacobian. Energy 0.5 m v_par^2 + mu B is still exactly conserved in a static field, so I used it as the accuracy check. P_phi is no longer conserved once the ripple is on.
6. **Ripple runs.** 400 alphas per machine born anywhere in the plasma (same sampling, cut at psiN 0), run with all four ripple levels on the same alphas: SPARC for 1 ms at 4 ns, ITER-like for 3 ms at 20 ns. A second, targeted run used 150 alphas per machine born at psiN 0.3 or more with |v_par/v| < 0.5 (the trapped and barely passing alphas that ripple acts on), with delta0 = 0 and 1%: SPARC for 2 ms, ITER-like for 6 ms. Losses are counted at the LCFS.
7. **Goldston-White-Boozer threshold.** On the outboard midplane, where deeply trapped bananas turn, I computed delta_GWB = (eps / (pi N q))^(3/2) / (rho q'), with eps = r / R_axis, q from the equilibrium, q' = dq/dr along the midplane and rho = m v / (Q B) for a 3.5 MeV alpha. Banana tips are expected to wander stochastically where delta(R) > delta_GWB. I also mapped the ripple-well parameter alpha* = eps |sin theta| / (N q delta); local wells exist where alpha* < 1.

## New validation

| Check | SPARC v32 | ITER-like |
|---|---|---|
| div B from the analytic Jacobian, worst of 2000 random points (delta0 = 1%) | 8.9e-16 T/m (largest field gradient sampled 16 T/m) | 1.4e-14 T/m (largest gradient 129 T/m) |
| div B by centered finite differences, relative to the field gradient | 3.5e-8 | 1.4e-6 |
| Ripple (Bmax - Bmin)/(Bmax + Bmin) at the outboard LCFS, delta0 = 1% | 0.93% of total \|B\| (1% of B_phi) | 0.89% of total \|B\| (1% of B_phi) |
| Same, at the magnetic axis: measured vs formula | 0.0132% vs 0.0133% | 0.0121% vs 0.0124% |
| Boris energy, worst particle | 1.7e-13 relative | 1.3e-13 relative |
| Guiding-center energy, worst particle, no ripple / with ripple | up to 2.8e-4 / up to 1.2e-3 | up to 1.3e-4 / up to 1.6e-4 |
| New guiding-center total vs Module 10's 10-surface total (peaked) | 0.84 +/- 0.07% vs 0.91% | 0.137 +/- 0.009% vs 0.134% |

The ripple measured on |B| is a little under delta0 at the edge because the poloidal field adds magnitude that does not ripple. The delta0 I quote is ripple in B_phi.

## New observed results

**Full-orbit prompt loss, peaked birth profile (crossing the LCFS, +/- 1 standard error):**

| | SPARC v32 | ITER-like |
|---|---|---|
| Full orbit (Boris) | **1.64 +/- 0.11%** (6.7% relative error) | **0.326 +/- 0.018%** (5.4% relative error) |
| Guiding center, same births | 0.84 +/- 0.07% | 0.137 +/- 0.009% |
| Full orbit minus guiding center, same alphas | 0.80 +/- 0.08 percentage points | 0.188 +/- 0.014 percentage points |
| Ratio full orbit / guiding center | 1.95 | 2.37 |
| Alphas with the same verdict in both models | 90.7% (185 lost only in full orbit, 1 only in guiding center) | 90.9% (364 only in full orbit, 0 only in guiding center) |
| Innermost birth psiN with a loss: full orbit / guiding center | 0.589 / 0.641 | 0.764 / 0.792 |
| Full-orbit loss time, median / 99th percentile | 1.6 us / 9.7 us | 4.4 us / 25.9 us |
| Particles that started outside the LCFS (guiding center inside) | 28 of 2000, 0.002% of births | 78 of 4000, 0.0007% of births |
| Flat birth profile, full orbit / guiding center | 24.6% / 18.5% | 15.2% / 10.5% |

Figure 4 (`fig4_fullorbit_prompt.png`) shows the totals and the loss fraction in psiN bins for both models.

**Ripple, main runs (400 alphas each, the same alphas at every ripple level):**

| delta0 at outboard edge | 0 | 0.1% | 0.3% | 1% |
|---|---|---|---|---|
| SPARC v32, lost in 1 ms (of 400) | 89 | 89 | 89 | 93 |
| SPARC v32, peaked-profile loss | 1.03 +/- 0.21% | 1.03% | 1.03% | 1.10% |
| ITER-like, lost in 3 ms (of 400) | 42 | 42 | 42 | 48 |
| ITER-like, peaked-profile loss | 0.160 +/- 0.045% | 0.160% | 0.160% | 0.198% |

At 0.1% and 0.3% ripple, the set of lost alphas was identical to the no-ripple set in both machines. At 1%, the same-alpha difference was +0.073 +/- 0.041 percentage points (SPARC) and +0.038 +/- 0.019 points (ITER-like), and no alpha that was lost without ripple was saved by it. The four extra SPARC losses were born at psiN 0.82 to 0.93 and were lost at 0.001, 0.001, 0.036 and 0.186 ms. The six extra ITER-like losses were born at psiN 0.88 to 0.995 and were lost between under 0.001 ms and 0.74 ms, with |v_par/v| from 0.01 to 0.39.

**Ripple, targeted trapped-alpha runs (150 alphas, psiN 0.3 or more, |v_par/v| < 0.5):** SPARC, 2 ms: 39 lost with no ripple, 43 with 1%. The 4 extra were born at psiN 0.77 to 0.945 with |v_par/v| 0.11 or less, lost at 0.002 to 0.58 ms. ITER-like, 6 ms: 24 lost with no ripple, 26 with 1%. The 2 extra were born at psiN 0.884 and 0.936, lost at 0.004 and 1.71 ms.

**GWB threshold vs where losses appeared:**

| delta0 | 0.1% | 0.3% | 1% |
|---|---|---|---|
| SPARC v32: delta > delta_GWB outward of psiN | 0.66 | 0.49 | 0.27 |
| ITER-like: delta > delta_GWB outward of psiN | 0.80 | 0.66 | 0.47 |
| SPARC v32: part of the psiN 0.9 surface with ripple wells (alpha* < 1) | 6% | 13% | 25% |
| ITER-like: same | 4% | 11% | 23% |

Every ripple-added loss (8 in SPARC, 8 in ITER-like, main and targeted runs together) was born outward of the GWB onset surface for its ripple level. None was born inward of it. But no ripple-added loss was born between the onset surface and psiN 0.77, even though 316 of 400 SPARC main-run births and 258 of 400 ITER-like births sat outward of the 1% onset.

Figure 5 (`fig5_ripple_loss.png`) shows the extra loss against delta0 and the cumulative loss against time.

## New interpretation

Full orbits roughly double the prompt loss. The ratio is 1.95 for SPARC and 2.37 for ITER-like, at the top of the 1.4 to 2 range the small Module 10 samples suggested. The difference is one-directional: almost every disagreement is an alpha that the full orbit loses and the guiding center keeps, and the innermost lost birth moves inward (psiN 0.641 to 0.589 in SPARC, 0.792 to 0.764 in ITER-like). That matches the picture of a gyrating particle whose orbit touches the LCFS while its guiding center stays just inside. Particles that started outside the LCFS contribute almost nothing (0.002% and 0.0007% of births), so the gap is not an artifact of the starting placement. The larger ratio in ITER-like makes sense with its larger alpha gyroradius (about 6 cm vs 2.6 cm), but the absolute loss is still 5 times lower than SPARC v32. Counting a touch of the LCFS as a loss is stricter for a full orbit than for a guiding center, so the full-orbit numbers are an upper bound on what reaches a wall, and the guiding-center numbers a lower bound on what crosses the LCFS.

Ripple at 0.1% and 0.3% did nothing measurable here, and 1% added a small loss that is near the edge of statistical detection (1.8 standard errors in SPARC, 2.0 in ITER-like). The ripple-added losses are edge-born, mostly trapped or barely passing alphas, and several are lost within microseconds. My reading is that ripple mostly tips over bananas that were already close to the LCFS, rather than carrying deeply confined alphas out by stochastic diffusion. The GWB comparison is consistent in direction (no extra loss inward of the onset surface) but the losses sit well outward of it. Two explanations fit and this run cannot tell them apart: stochastic diffusion of banana tips from psiN 0.3 to 0.7 may need longer than 1 to 6 ms, and the midplane evaluation of delta_GWB with a Z-independent ripple model is only approximate. Real 3.5 MeV alphas slow down over hundreds of ms, so these runs cover only the start of their lives.

## New limitations

- Ripple runs are small (400 + 150 alphas per machine), so a 1% ripple effect of under about 0.1 percentage points is only resolved to about 2 standard errors. Runs of 1 to 6 ms are far shorter than the alpha slowing-down time.
- The ripple model has no Z dependence and uses the same N = 18 and the same outboard normalization for both machines. Real SPARC and ITER ripple maps come from their coil shapes, and ITER uses ferritic inserts to reduce ripple.
- Ripple is done with guiding centers only. Full orbits would raise the counts, as part 1 shows for the prompt loss.
- Losses are still counted at the LCFS, with no wall, no collisions and no slowing down.

## New files

- `src/fastfield.py`: numba spline, field with ripple, Boris and 3D guiding-center kernels.
- `src/m10b.py`: drivers (`prompt` and `ripple` modes). `src/gwb.py`: ripple amplitude, div B and GWB checks. `src/m10b_collect.py`: writes `results_v2.json`. `src/m10b_figs.py`: figures 4 and 5. `src/test_fast.py`: kernel checks against scipy and Module 3.
- Compute: full orbit 157 s + 357 s, matching guiding center 34 s + 23 s, ripple main runs 602 s (SPARC) + 264 s (ITER), targeted runs 133 s + 91 s, on 2 shared cores (about 28 minutes).
