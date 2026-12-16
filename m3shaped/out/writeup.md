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
