# Module 10, part 2: toroidal-field ripple and alpha losses

## Question

Module 10 found that 0.91% of 3.5 MeV alphas leave my SPARC-target design v32 on their first orbit (0.13% for the ITER-like case), with a perfectly axisymmetric field. Real tokamaks have a finite number of toroidal field (TF) coils, so the field is a little stronger under each coil than between coils. How many more alphas does that ripple lose, and does the Goldston-White-Boozer (GWB) estimate predict where it starts?

## Method

1. **Ripple model.** I added the field of N = 18 discrete coils (SPARC has 18) as a vacuum harmonic: B_rip = grad[(F_edge delta0 / N)(R/R_out)^N sin(N phi)]. This gives B_phi = (F/R)(1 + delta(R) cos N phi) plus a small B_R term, with delta(R) = delta0 (R/R_out)^18. R_out is the outboard-midplane radius of the separatrix (2.393 m for SPARC v32, 8.20 m for ITER-like), so delta0 is the ripple at the outboard edge. This is close to delta0 exp((R - R_out)/w) with w = R_out/18 = 0.133 m (SPARC) and 0.456 m (ITER-like). Because it is an exact solution of Laplace's equation, div B = 0 and curl B = 0 hold exactly. The ripple depends on R only. It does not grow toward the TF-coil legs above and below the midplane the way a real D-shaped coil set does.
2. **Orbits.** The Module 10 guiding-centre equations (B* form, RK4) are now fully 3D. |B|, b and curl b all depend on phi, so the grad-B drift from the ripple and the mirror force along the field line from the ripple are both included. The code is compiled with numba. A particle counts as lost the first time its guiding centre crosses the separatrix, using the same rule as before.
3. **Births.** In the SPARC scan, 800 alphas (two batches of 400 with different seeds) were born uniformly in volume between psiN 0.5 and 1, with isotropic pitch and a random toroidal angle. Each alpha was weighted by the peaked profile (1 - psiN)^2. That region holds 14.3% of peaked-profile births (57.5% of flat-profile births). For births inside psiN 0.5 I used the earlier 4320-alpha result, which found zero prompt loss there, and I checked that assumption with one extra run at the largest ripple (150 alphas, psiN 0.2 to 0.5). The ITER-like scan used 250 alphas at psiN 0.5 to 1. Every ripple amplitude uses exactly the same births, so the difference from delta0 = 0 is measured alpha by alpha.
4. **Follow time.** I measured the bounce time of trapped alphas without ripple: about 4.7 us for SPARC (3.3 to 7.5 us) and 12.5 us for ITER-like (11 to 17 us). I followed alphas for 3 ms in SPARC (about 640 bounce times) and 6 ms in ITER-like (about 480). Slowing down is left out. A rough estimate of the alpha slowing-down time is about 0.3 s at 3e20 m^-3 and 20 keV, so the follow time is about 1% of it. Time steps were 8 ns (SPARC) and 20 ns (ITER-like).
5. **GWB threshold.** delta_GWB = (eps / (pi N q))^(3/2) / (rho q'). Here rho is the gyroradius at the full 3.5 MeV speed and q' = dq/dr, both evaluated on the outboard midplane of each surface. Source: Goldston, White and Boozer, Phys. Rev. Lett. 47, 647 (1981). I used this coefficient in the form it is usually quoted, but I did not re-derive it, so treat the coefficient as unverified. I tested it two ways. First, I found where the outboard-midplane ripple exceeds delta_GWB. Second, for every alpha still confined without ripple, I followed its orbit for 60 us without ripple, located its outermost banana tip, and called the alpha "GWB-stochastic" if delta(R_tip) > delta_GWB(psiN_tip).

## Validation

| Check | SPARC v32 | ITER-like |
|---|---|---|
| delta0 = 0, the same 4320 births as Module 10, 3D code: verdicts that changed | 0 of 4320 (359 lost in both, loss times identical) | 0 of 4320 (80 lost in both) |
| same run, profile-weighted prompt loss | 0.914% (old 0.914%) | 0.134% (old 0.134%) |
| same run, random starting phi instead of phi = 0 | 0 of 4320 changed | not run |
| delta0 = 0 scan (3 ms): alphas lost after 40 us | 0 of 800 (latest loss 10 us) | 0 of 250 |
| div B of the ripple field (3000 random points) | 9e-16 T/m | 1.4e-14 T/m |
| ripple on the axis, model vs measured from |B|, delta0 = 1% | 0.0133% vs 0.0132% | 0.0124% vs 0.0121% |
| ripple at the outboard edge, measured from |B|, delta0 = 1% | 0.93% (B_pol does not ripple, so it dilutes the ratio) | 0.89% |
| energy error, median / worst particle over the follow time | 1e-4 / 6.6e-3 (worst cases are fast passing alphas) | 1e-7 to 4e-6 / 8e-5 |
| time-step halving (8 to 4 ns), delta0 = 2%, all 13 ripple-lost alphas + 60 confined trapped ones from batch 1 | 1 of 73 verdicts changed (one confined alpha became lost); worst energy error 3.3e-4 | not run |
| ripple wells: direct test (does b.grad|B| change sign within one ripple period?) vs alpha_rw = eps |sin theta| / (N q delta) < 1, 360 points per surface | agreement 98%, 94%, 90% at psiN 0.5, 0.8, 0.95 (delta0 0.3%); 97%, 94%, 92% (delta0 1%) | 99%, 99%, 96% (0.3%); 99%, 99%, 97% (1%) |
| outboard half-width of the well region, psiN 0.95, delta0 1%: direct vs formula | 44 deg vs 48 deg | 38 deg vs 44 deg |

The formula slightly overpredicts the well region in SPARC v32 near the edge, where the plasma is strongly shaped (kappa 1.88). The eps sin(theta) model of |B| along a field line assumes circular surfaces. The one verdict that changed under step halving belongs to a stochastic orbit. In that regime individual orbits are chaotic, so I treat the loss fractions, not single verdicts, as the result.

## Observed results

Loss fraction within the follow time, peaked birth profile, as a percentage of all alphas born (1 standard error). "Extra" is the paired ripple-induced part.

| delta0 at outboard edge | 0 | 0.1% | 0.3% | 0.5% | 1% | 2% |
|---|---|---|---|---|---|---|
| SPARC v32 total | 0.89 +/- 0.10 | 0.89 | 0.89 | 0.97 +/- 0.11 | 1.11 +/- 0.12 | 1.35 +/- 0.16 |
| SPARC v32 extra from ripple | 0 | 0 (0 of 400) | 0.0005 (1 of 400) | 0.08 +/- 0.02 (14 of 800) | 0.22 +/- 0.06 (23 of 800) | 0.46 +/- 0.12 (35 of 800) |
| SPARC v32 extra, flat profile | 0 | 0 | 0.14 | 1.0 +/- 0.3 | 1.7 +/- 0.3 | 2.4 +/- 0.4 |
| ITER-like total | 0.048 +/- 0.014 | not run | not run | 0.049 | 0.055 | 0.10 +/- 0.04 |
| ITER-like extra from ripple | 0 | | | 0.001 (1 of 250) | 0.006 (3 of 250) | 0.05 +/- 0.04 (6 of 250) |

- At delta0 = 2% the inner check (psiN 0.2 to 0.5) lost 1 of 150 alphas, which was born at psiN 0.48 with small pitch and lost at 0.30 ms. Adding it raises the SPARC extra loss to 0.63 +/- 0.21% and the total to 1.52%. Because the check is only one particle, it is very uncertain.
- Timing (SPARC): at 2%, 26 of 35 ripple losses happen within 0.1 ms, 34 by 1 ms and 35 by 2 ms. At 1% the count is flat (23 of 23) after 0.8 ms. At 0.5%, 9 of 14 happen within 0.1 ms, but the count is still rising at 3 ms (12 by 2 ms, 14 by 3 ms).
- Where the lost alphas come from (SPARC, 2%): 27 of 35 were born on the outboard side (R > 2.1 m), and 29 of 35 had small pitch (|v_par/v| < 0.3). All 35 crossed the separatrix on the outboard side (R > 2.2 m), and 33 of 35 crossed above the midplane, which is the direction of the vertical drift. Ripple-lost births go as deep as psiN 0.51 in the main scan. 3 of the 35 showed no banana tips in a 60 us orbit without ripple, so they were passing alphas. Two of those were born at psiN 0.92 to 0.96 with |v_par/v| of about 0.9, which puts them just inside the separatrix.
- GWB onset on the outboard midplane (the innermost psiN where delta > delta_GWB): SPARC 0.66, 0.49, 0.39, 0.27, 0.16 for delta0 0.1, 0.3, 0.5, 1, 2%. ITER-like 0.79, 0.65, 0.58, 0.47, 0.36.
- GWB banana-tip test, SPARC, both batches. Ripple-lost / tips predicted stochastic vs ripple-lost / tips not predicted stochastic: 0.5%: 10/46 (22%) vs 3/151 (2%). 1%: 17/59 (29%) vs 5/138 (4%). 2%: 25/67 (37%) vs 7/130 (5%). Batch 1 only: 0.3%: 1/10 vs 0/82. 0.1%: 0/5 vs 0/87. ITER-like: 0.5%: 1/8 vs 0/86. 1%: 2/9 vs 1/85. 2%: 3/14 vs 3/80.
- Side result on the axisymmetric numbers. The volume Monte Carlo at delta0 = 0 gives an ITER-like prompt loss of 0.048 +/- 0.014%, not the Module 10 value of 0.13%. In the new sample ITER-like losses are zero below psiN 0.9 (0 of 182 alphas) and then rise to 23% at 0.90 to 0.95 and 73% at 0.95 to 1. Module 10 interpolated linearly between its psiN 0.8 surface (0.8%) and its 0.9 surface (17.6%), which overcounts births between those surfaces. SPARC agrees with Module 10 (0.89 +/- 0.10% vs 0.91%).

## Interpretation

Ripple adds measurable alpha loss in SPARC v32 starting somewhere between 0.3% and 0.5% edge ripple. At 1% it raises the peaked-profile loss by about a quarter (0.89% to 1.11%), and at 2% by about half (to 1.35%, or 1.5% if the one inner-region loss is real). In the ITER-like case the extra loss is roughly ten times smaller in absolute terms, because its alphas sit much farther, in gyroradii, from the edge. I think the difference has the same cause as the prompt-loss difference in Module 10: v32 holds alphas with less poloidal flux relative to its size, so its bananas are fatter and the outer half of the plasma reaches into the rippled region.

Two loss channels show up. (1) Ripple-well trapping. Alphas with almost no parallel velocity on the outboard side get caught between two coils and drift straight up out of the plasma in a few microseconds (Figure 8, left). This is why most losses are fast and why they leave above the midplane. (2) Stochastic banana diffusion. The banana tip gets a small radial kick each bounce, the kicks add up like a random walk, and the alpha eventually reaches the edge (Figure 8, right: one alpha wandered between psiN 0.35 and 0.9 for 0.8 ms before it was lost). This channel is slow, and at 0.5% ripple it had not finished after 3 ms. So at low ripple the 3 ms numbers are lower bounds on the loss over a full slowing-down time.

GWB picks out the right alphas. An alpha whose banana tip is in the GWB-stochastic zone was 5 to 10 times more likely to be lost than one outside it. But taken as a loss predictor, the formula overpredicts. Only 22 to 37% of the "stochastic" trapped alphas were lost within 3 ms, and GWB says the outboard midplane is stochastic down to psiN 0.27 at 1% ripple, yet none of the 800 alphas born inside psiN 0.6 was ripple-lost at 1% (2 were at 2%). Part of the gap is time (diffusion is still going at low ripple). Part may be the O(1) coefficient, which later papers recalibrate, and part is that I evaluate the threshold with outboard-midplane flux-surface values in a strongly shaped plasma.

## Limits

- The ripple model depends on R only. Real TF ripple also grows off the midplane toward the coil legs, so banana tips near the top and bottom of the plasma see less ripple here than in a real machine. That likely makes my numbers low. The delta0 values are a scan, not SPARC's actual ripple. I did not compute the real v32 TF-coil ripple.
- There are no collisions, no slowing down, no pitch-angle scattering and no radial electric field. The follow time is about 1% of the slowing-down time, so the slow stochastic losses are underestimated, most of all at 0.5% and below.
- Loss means crossing the separatrix. A ripple-trapped alpha leaving above the outboard midplane would hit the first wall in a localized spot, but no wall heat loads are computed. The orbits are guiding-centre only, and full-orbit effects (Module 10 found the guiding centre underestimates edge prompt loss by 1.4 to 2 times) are not included in the 3D runs.
- Statistics are thin: 800 SPARC alphas (400 at 0.1% and 0.3%), 250 ITER-like alphas, and no 0.1% or 0.3% runs for ITER-like. The inner-region check is a single run at 2% with one lost alpha.
- RK4 does not conserve energy exactly. Over 3 ms the worst SPARC particle drifts 0.66% in energy (median 1e-4). The step-halving check on stochastic orbits changed 1 of 73 verdicts.

## Files

- `src/fastfield.py`: numba kernels. The axisymmetric spline field plus the ripple harmonic, 3D guiding-centre RK4 (`gc_run`), single-orbit tracer (`gc_trace`), and Boris full orbit from Module 10b.
- `src/ripple.py`: `val0` (delta0 = 0 rerun of the Module 10 ensemble), `scan` (ripple scan), `recheck` (time-step check).
- `src/gwb2.py`: ripple amplitude, div B, the ripple-well test and the GWB profile. `src/gwb_tips.py`: the banana-tip GWB test. `src/orbit.py`: bounce times and example orbits. `src/make_ripple.py`: results_ripple.json and Figures 6 to 8.
- Figures: `fig6_ripple_loss_vs_delta.png`, `fig7_ripple_loss_births.png`, `fig8_ripple_orbits.png`.
- Compute: about 50 min on 2 CPU cores (SPARC scan 2 x about 18 min, ITER-like scan 6 min, checks 6 min).
