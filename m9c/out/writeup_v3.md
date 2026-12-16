# Module 3b: deuteron orbits in a shaped Grad-Shafranov equilibrium

Manav S. Thompson

## Question

Module 3 traced deuterons in an analytic circular tokamak. Do the same orbit tools still agree with simple theory when the field comes from a real shaped equilibrium (my Module 2 ITER-like solution), and what changes when triangularity flips sign? I measured (1) trapped fraction vs flux surface, (2) banana width at 10 keV and 100 keV, (3) energy and magnetic moment conservation, and (4) a positive vs negative triangularity comparison.

## Method

- Equilibria: re-ran the Module 2 fixed-boundary solver (257 grid points in R, 2.8 s each) for R0 = 6.2 m, a = 2.0 m, B0 = 5.3 T, Ip = 15 MA, κ = 1.7, βp = 0.65, with δ = +0.33 and δ = −0.33. Saved ψ on the (R, Z) grid.
- Field: bicubic spline of ψ, with B_R = −ψ_Z / R, B_Z = ψ_R / R, B_φ = F(ψ) / R (Module 2 convention), F from a cubic spline of the solver's own F profile. |B|, ∇|B| and curl b come from analytic derivatives of the spline.
- Pushers: unchanged Module 3 code. Guiding center: RK4 drift-kinetic equations with B*, step 20 cm of path length. Full orbit: Boris, 25 steps per gyration, launched so that its first-order guiding center matches the GC launch.
- Trapped fraction: on 7 surfaces (ψN = 0.05 to 0.85), launch 300 deuterons at 10 keV from the outboard midplane with pitch λ = v∥/v on a uniform grid in (−1, 1) (bin width 1/150), and classify each as trapped (v∥ changes sign) or passing (poloidal angle about the axis advances 2π), within 1.6 ms. Compare with the local formula f = √(1 − B_launch / B_max), where B_max is the maximum |B| on the traced flux surface, and with the Module 8 flux-surface trapped fraction f_t (same code, run on these surfaces).
- Banana width: launch at ψN = 0.1, 0.3, 0.6, with λ = ±0.3, 0.6, 0.9 times the trapping boundary λ_c, at 10 and 100 keV (72 orbits per equilibrium). Width = radial distance between the launch point and the opposite-sign midplane crossing. Compare with the first-order estimate Δ = 2 m |v∥| / (e B_pol), B_pol at the launch point, and with a semi-analytic root of exact energy, μ and P_φ conservation.

## Validation

| Check | δ = +0.33 | δ = −0.33 |
|---|---|---|
| q95, field-line tracing (3 poloidal turns) | 2.72584 | 2.29727 |
| q95, Module 2 contour integral | 2.72584 | 2.29727 |
| q0, tracing near axis, extrapolated | 0.87549 | 0.89232 |
| q0, Module 2 (axis Hessian) | 0.87549 | 0.89232 |
| max \|div B\| over 6208 points (T/m) | 1.0e-8 | 2.2e-8 |
| median size of one div B term (T/m) | 0.25 | 0.22 |
| ∇\|B\| and curl b vs finite differences (rel.) | 6e-11 | 8e-11 |

Traced field lines stayed on their starting surface to |ΔψN| ≤ 3.4e-7 after 3 turns.

## Observed results

**Trapped fraction (10 keV, 2100 orbits per equilibrium).**

| ψN | orbits (+δ) | local formula (+δ) | Module 8 f_t (+δ) | orbits (−δ) | local formula (−δ) | Module 8 f_t (−δ) |
|---|---|---|---|---|---|---|
| 0.05 | 0.333 | 0.338 | 0.351 | 0.327 | 0.330 | 0.348 |
| 0.20 | 0.463 | 0.465 | 0.482 | 0.453 | 0.454 | 0.486 |
| 0.50 | 0.573 | 0.572 | 0.590 | 0.557 | 0.558 | 0.606 |
| 0.85 | 0.653 | 0.654 | 0.661 | 0.640 | 0.639 | 0.705 |

- Largest |orbit − local formula| over all 7 surfaces: 0.0043 (+δ), 0.0034 (−δ). One pitch bin is 0.0067 in λ.
- Undecided after 1.6 ms: 2 of 2100 (+δ), 1 of 2100 (−δ).
- Largest radial excursion of any orbit in ψN: 0.016.

**Banana width (ψN = 0.3, λ = 0.6 λ_c, v∥ > 0 / v∥ < 0).**

| | GC, 10 keV | estimate, 10 keV | GC, 100 keV | estimate, 100 keV | full orbit, 10 / 100 keV |
|---|---|---|---|---|---|
| δ = +0.33 | 1.08 / 1.06 cm | 1.10 cm | 3.41 / 3.36 cm | 3.49 cm | 1.074 / 3.418 cm |
| δ = −0.33 | 0.98 / 0.97 cm | 1.01 cm | 3.12 / 3.06 cm | 3.20 cm | 0.980 / 3.127 cm |

- All 72 orbits per case were trapped. GC width / first-order estimate: 0.94 to 1.04 (mean 0.970) for +δ, 0.93 to 1.04 (mean 0.965) for −δ.
- GC width vs the exact-invariant root: within 1.0% for every orbit.
- Full-orbit width vs GC width: within 0.3% in all four full-orbit runs.
- B_pol at the ψN = 0.3 launch point: 1.131 T (+δ), 1.203 T (−δ). 10 keV bounce time there: 0.173 ms (+δ), 0.197 ms (−δ).

**Conservation.**

- GC energy: max relative error 1.4e-6 (trapped scans, 8000 steps), 4.7e-7 (banana runs). GC P_φ drift ≤ 1.0e-7 of e ψ_axis. μ is a fixed parameter in the GC equations, so it is conserved exactly by construction.
- Full orbit (Boris): energy error ≤ 4.5e-14. μ oscillates by 0.22% peak to peak at 10 keV and 0.69% at 100 keV, and after one bounce period its 5-gyration average is back within 1.1e-4 (10 keV) and 3.6e-4 (100 keV) of the start. P_φ drift ≤ 7.1e-7 of e ψ_axis.

## Interpretation

- The guiding-center trapped fraction matches √(1 − B_launch / B_max) to within one pitch bin on every surface, in both shapes. In this equilibrium the local mirror condition with the true B_max of the shaped surface is enough; finite orbit width at 10 keV (ψN excursions of 0.007 to 0.016) did not produce a shift larger than my pitch resolution. The slightly negative difference on the innermost surfaces is about the size of the half-bin quantization, so I do not read it as a physical effect.
- The Module 8 f_t is a different quantity (a flux-surface average used for bootstrap current), so it is not expected to equal the midplane launch fraction. It runs 0.7 to 1.9 points above it for +δ, but 1.8 to 6.5 points above for −δ.
- Negative triangularity at the same ψN gives a slightly lower midplane trapped fraction (0.8 to 1.6 points lower by the formula, 0.3 to 1.7 by the orbit counts) but a higher surface-averaged f_t. My reading: the −δ surfaces put more of their length at large R, where B is low, so a larger share of the whole surface is in the trapping region even though the outboard-midplane mirror ratio is a little smaller.
- The first-order banana estimate is good to about 3% on average and about 7% at worst. The exact-invariant root matches the GC to 1%, so the remaining gap comes from the estimate's simplifications (B_pol and R taken at the launch point, B_φ / B set to 1), not from the pusher. Full orbit and GC widths agree to 0.3%, so first-order guiding-center theory holds here even at 100 keV, where the gyroradius is about 1 cm.
- Bananas in the −δ case are 6 to 13% narrower at the same ψN and λ / λ_c. That follows the higher outboard B_pol (4%, 6% and 10% higher at ψN = 0.1, 0.3, 0.6), which is tied to its lower q at the same 15 MA. So it is not a pure shape effect.

## Limitations

- One energy (10 keV) for the trapped-fraction scan; a 100 keV scan would test finite-orbit-width effects more strongly.
- Pitch resolution 1/150 limits the trapped-fraction comparison to about ±0.003.
- Comparing the two shapes at equal ψN mixes geometry with the different q profiles (q95 2.73 vs 2.30 at fixed Ip). A fair test would hold q95 fixed.
- Fixed-boundary equilibria with no X-point, no collisions, no electric field. Only 4 full-orbit particles, each for 1.3 bounce periods.
- Banana widths are measured at the outboard midplane only.

## Matched q95 comparison

### Method

- Re-solved the δ = −0.33 equilibrium with the same Module 2 solver, grid (257 points in R), βp = 0.65 and profile shapes, changing only Ip. Bisection on Ip between 11.5 and 14.0 MA, stopping once q95 was within 0.1% of the δ = +0.33 value (2.72584), well inside the 0.5% target. Eight solves, about 2.3 s each.
- Reran the banana-width scan in this new equilibrium with the identical launch set: ψN = 0.1, 0.3, 0.6, λ = ±0.3, 0.6, 0.9 λ_c, 10 and 100 keV (36 orbits), same guiding-center pusher and 20 cm step. The δ = +0.33 and 15 MA δ = −0.33 widths are the earlier runs, unchanged. Width ratio = (δ = −0.33 width) / (δ = +0.33 width) for each matching launch, then averaged over the 6 launches per surface and energy.
- Reran the 10 keV trapped-fraction scan on the same 7 surfaces with a coarser pitch grid (200 pitches per surface, bin width 0.01 instead of 1/150) to keep the compute short: 1400 orbits, 8000 steps, 133 s.

### Observed numbers

| | δ = +0.33, 15 MA | δ = −0.33, 15 MA | δ = −0.33, matched q95 |
|---|---|---|---|
| Ip (MA) | 15.000 | 15.000 | 12.633 |
| q0 | 0.875 | 0.892 | 1.052 |
| q95 | 2.7258 | 2.2973 | 2.7277 (+0.07%) |
| q at ψN = 0.1 / 0.3 / 0.6 | 0.929 / 1.065 / 1.412 | 0.941 / 1.064 / 1.364 | 1.110 / 1.258 / 1.617 |

Banana width ratio, δ = −0.33 over δ = +0.33 (mean of 6 launches, range in brackets):

| ψN | matched Ip, 10 keV | matched Ip, 100 keV | matched q95, 10 keV | matched q95, 100 keV | B_pol ratio at launch, matched q95 |
|---|---|---|---|---|---|
| 0.1 | 0.938 (0.937 to 0.939) | 0.938 (0.934 to 0.943) | 1.121 (1.118 to 1.123) | 1.120 (1.110 to 1.133) | 0.876 |
| 0.3 | 0.911 (0.908 to 0.912) | 0.912 (0.908 to 0.916) | 1.100 (1.098 to 1.103) | 1.100 (1.095 to 1.105) | 0.896 |
| 0.6 | 0.876 (0.874 to 0.878) | 0.875 (0.873 to 0.880) | 1.068 (1.062 to 1.071) | 1.069 (1.067 to 1.070) | 0.927 |

- All 36 matched-q95 orbits were trapped. GC energy error ≤ 2.4e-8 in the 10 keV banana runs.
- The magnetic axis position did not change with Ip (R_axis = 6.5504 m in both δ = −0.33 solves).

Trapped fraction at matched q95 (10 keV, 1400 orbits):

| ψN | 0.05 | 0.1 | 0.2 | 0.35 | 0.5 | 0.7 | 0.85 |
|---|---|---|---|---|---|---|---|
| orbits | 0.325 | 0.390 | 0.455 | 0.520 | 0.560 | 0.610 | 0.645 |
| √(1 − B_launch / B_max) | 0.331 | 0.389 | 0.456 | 0.518 | 0.563 | 0.612 | 0.646 |
| Module 8 f_t | 0.348 | 0.411 | 0.485 | 0.555 | 0.606 | 0.664 | 0.705 |

- Largest |orbit − formula|: 0.0055, below one pitch bin (0.01). Undecided orbits: 1 of 1400.
- The local formula at matched q95 is 0.0005 to 0.0069 higher than at 15 MA (larger change on outer surfaces). It is still below the δ = +0.33 values on every surface.

### Interpretation

- Matching q95 flips the result. At 15 MA the negative-δ bananas were 6 to 13% narrower; at matched q95 they are 7 to 12% wider. So the earlier "narrower bananas" were a current effect, not a shape advantage. Lowering Ip by 16% weakens B_pol everywhere, and the banana width goes roughly as 1/B_pol: the width ratios track 1/(B_pol ratio) to within about 2%.
- Matching q95 does not match the whole q profile. With βp and profile shapes fixed, lowering Ip raises q roughly uniformly, so the matched-q95 case has q0 = 1.05 instead of 0.88 and 15 to 19% higher q on the three launch surfaces. Inside ψN ≈ 0.3 the two 15 MA cases actually had nearly the same q, so the ψN = 0.1 and 0.3 bananas are now being compared at mismatched local q. A fairer core comparison would match q on the launch surface itself, or match the full profile by changing the current profile shape, which this solver's fixed profile shapes cannot do.
- The ratio barely depends on energy (10 vs 100 keV agree within 0.002), which fits a geometric scaling of the orbit width rather than a finite-orbit-width effect.
- The trapped fraction still matches √(1 − B_launch / B_max) to within one pitch bin. That is expected because the mirror ratio along a surface is set mostly by B_φ ∝ 1/R, which changing Ip hardly touches; the formula values moved by less than 0.007.
- Limitation for this section: one Ip bisection target (q95 only), one δ = −0.33 matched solve, and a coarser pitch grid than the 15 MA trapped scans.

## Matched local q comparison

### Method

- Goal: compare the two shapes at the same q on the surface where each banana is launched, since matching q95 raised core q by 15 to 19%.
- For each launch surface ψN = 0.1, 0.3, 0.6, the δ = −0.33 equilibrium was re-solved with Ip found by bisection (bracket 13.5 to 16.5 MA) until q(ψN) matched the δ = +0.33, 15 MA value at that same ψN. Tolerance asked: 0.5%; bisection stopped at 0.1%. Same solver, 257 grid, βp = 0.65 and profile shapes as before; only Ip changes. q was evaluated directly at ψN with the solver's q_profile for both shapes.
- This gives three separate δ = −0.33 equilibria, one per surface. Each was used only for its own surface.
- Orbits: same launches as before (outboard midplane, λ/λc = ±0.3, 0.6, 0.9; 10 and 100 keV deuterons; RK4 guiding center, 8000 steps of 0.2 m). 12 orbits per surface, 36 in total.
- On each surface the code also records B_pol at the outboard launch point and the first-order width 2 m |v∥| / (e B_pol) for each launch.
- Compute: 25 equilibrium solves (about 1.4 s each) and three orbit runs of about 100 s each, run in parallel. Under 4 minutes total.

### Observed numbers

Matching results:

| matched surface | target q (δ = +0.33, 15 MA) | δ = −0.33 q at that surface | Ip (MA) | q0 | q95 |
|---|---|---|---|---|---|
| ψN = 0.1 | 0.9286 | 0.9282 (−0.04%) | 15.211 | 0.881 | 2.265 |
| ψN = 0.3 | 1.0649 | 1.0652 (+0.02%) | 14.977 | 0.894 | 2.301 |
| ψN = 0.6 | 1.4116 | 1.4118 (+0.01%) | 14.484 | 0.923 | 2.379 |

Banana width ratio, δ = −0.33 over δ = +0.33, at matched local q (mean of 6 launches, range in brackets), with the launch-point quantities:

| ψN | orbit, 10 keV | orbit, 100 keV | first-order ratio | B_pol at launch, pos / neg (T) | B_pol ratio | \|v∥\| ratio |
|---|---|---|---|---|---|---|
| 0.1 | 0.925 (0.923 to 0.926) | 0.924 (0.920 to 0.930) | 0.926 | 0.701 / 0.739 | 1.055 | 0.977 |
| 0.3 | 0.913 (0.911 to 0.916) | 0.913 (0.910 to 0.917) | 0.918 | 1.131 / 1.202 | 1.063 | 0.975 |
| 0.6 | 0.912 (0.910 to 0.915) | 0.912 (0.910 to 0.916) | 0.919 | 1.408 / 1.497 | 1.063 | 0.977 |

All three matching rules side by side (orbit mean over both energies; first-order ratio in brackets):

| ψN | same Ip (15 MA) | same q95 (12.63 MA) | same local q |
|---|---|---|---|
| 0.1 | 0.938 (0.939) | 1.121 (1.118) | 0.925 (0.926) |
| 0.3 | 0.912 (0.916) | 1.100 (1.095) | 0.913 (0.918) |
| 0.6 | 0.876 (0.885) | 1.069 (1.062) | 0.912 (0.919) |

- All 36 local-q orbits were trapped. Largest GC energy error 3.4e-8; largest P_φ drift 4.8e-9 of Q ψ_axis.
- Orbit width over first-order estimate, per launch: 0.93 to 1.04, the same range as the earlier runs.
- The |v∥| ratio below 1 comes from λc: launches are set as fractions of λc = √(1 − B_launch / B_max), which is about 2.5% smaller on the δ = −0.33 surfaces.
- Figure: fig5_matched_local_q.png. Data: results_matched_local_q.json.

### Interpretation

- At matched local q the negative-δ bananas are 7 to 9% narrower on all three surfaces. This is close to the 15 MA result in the core (ψN 0.1 and 0.3, where the two 15 MA cases already had nearly equal q) and sits between the other two rules at ψN = 0.6.
- The first-order estimate explains the ratio to within 0.007 on every surface. It splits into two factors: B_pol at the outboard launch point is 5.5 to 6.3% higher for δ = −0.33, and |v∥| is about 2.5% lower because the trapped-passing boundary λc is lower. 0.977 / 1.055 ≈ 0.926 and 0.975 / 1.063 ≈ 0.917.
- Why B_pol can differ at equal q: q is an average around the whole flux surface, while the banana width depends on B_pol at the outboard midplane where the particle is launched. With δ = −0.33 the same q is reached with a larger share of the poloidal field on the outboard side. This is a reading of the launch-point numbers, not something tested separately here (B_pol was not sampled around the whole surface).
- Of the three rules, matched local q is the one that holds the most relevant quantity fixed for each surface, so it is the cleanest of the three tests of shape alone. Under it, the narrower bananas for δ = −0.33 survive. The flip seen at matched q95 came from raising q everywhere, not from shape.
- Energy still barely matters (10 vs 100 keV agree to within 0.001 in the mean), again pointing to a geometric effect.
- Limitations: one equilibrium per surface means the three green points are not one plasma; q matches only at the launch surface, not across the orbit's radial extent (bananas here are 0.5 to 7 cm wide, small next to the gaps between surfaces); fixed βp and profile shapes; outboard launches only; no full-orbit check for these equilibria.
