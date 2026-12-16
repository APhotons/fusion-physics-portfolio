# Module 13 (version 2): Is my equilibrium stable? Local ideal MHD stability of the Module 2 equilibria

Manav S. Thompson, fusion physics portfolio

## Question

Module 2 produced two ITER-like Grad-Shafranov equilibria (R0 6.2 m, a 2.0 m, kappa 1.7, B0 5.3 T, Ip 15 MA, beta_p 0.65), one with triangularity delta = +0.33 (q0 0.875, q95 2.726) and one with delta = -0.33 (q0 0.892, q95 2.297). An equilibrium is only useful if it is stable. This module asks two local questions on every flux surface:

1. Interchange: does the Mercier criterion hold?
2. Ballooning: where does each surface sit on the s-alpha diagram relative to the first-stability boundary?

It then raises beta_p at fixed Ip until the first surface crosses the ballooning boundary and compares the critical beta_N with the Troyon limit.

## Method

**Equilibria.** I regenerated them with the Module 2 fixed-boundary solver (257 radial grid points, a few seconds each), using the same profiles as before (p' proportional to (1 - psiN) and FF' proportional to (1 - psiN^2); version 1 of this writeup wrongly said (1 - psiN)^2, the code (PolyProfiles.power(2, 1)) has always used 1 - psiN^2. Flux surfaces are traced along rays from the magnetic axis on the bicubic psi spline (512 poloidal points). Every surface integral uses the periodic trapezoid rule.

**Mercier criterion.** I used the form of Bauer, Betancourt and Garabedian (1984) as written by Landreman and Jorge (2020, eqs. 4.16 to 4.20), D_Merc = D_shear + D_curr + D_well + D_geod > 0, which implements the criterion of Mercier (1960) and Greene and Johnson (1962). The flux label is the toroidal flux over 2 pi. For an axisymmetric equilibrium the needed pieces are:

- mu0 J.B = mu0 F dp/dpsi + B^2 dF/dpsi
- I = (1/2 pi) times the contour integral of B_pol dl
- |grad psi_t| = q R B_pol

I report the normalized index D_M = D_Merc / (4 D_shear). This equals -D_I in the notation of Glasser, Greene and Johnson (1975). A pressureless plasma has D_M = 1/4, and D_M < 0 means interchange unstable. In a cylinder it reduces to the Suydam (1958) form D_S = 1/4 + 2 mu0 p'(r) q^2 / (r B^2 q'(r)^2). As a comparison, I also evaluated the cylindrical Suydam limit for each surface, with r = midplane half-width and B = B0.

**s-alpha ballooning.** I used the ballooning equation of Connor, Hastie and Taylor (1978, eq. 10):

d/dth[(1 + (s th - alpha sin th)^2) F'] + alpha [cos th + sin th (s th - alpha sin th)] F = 0

For each s, I shoot the even marginal solution F(0) = 1, F'(0) = 0 out to th_max = 40 pi (80 to 160 pi for s < 0.3) with DOP853 at rtol 1e-9. A case is counted as unstable if F crosses zero, or if the asymptotic limit F + th F' at th_max is negative. The marginal alpha comes from a scan followed by bisection to 1e-4. Nothing here is a fitted curve. The table holds 35 shear values from 0.005 to 4, interpolated in log s, and every flagged surface was re-checked by direct shooting. On each surface:

- s = (r/q) dq/dr
- alpha = -2 mu0 R0 q^2 (dp/dr) / B0^2, with R0 = 6.2 m and B0 = 5.3 T
- r = midplane half-width of the surface

As a sensitivity test, I repeated everything with the volume-equivalent radius r_eq = sqrt(V / (2 pi^2 R0)).

**Beta scan.** I raised beta_p from 0.05 to 3.2 at Ip = 15 MA with the profile shapes held fixed. I bisected on beta_p to find (a) where max(alpha / alpha_crit(s)) over 0.05 <= psiN <= 0.95 first reaches 1 and (b) where min D_M first reaches 0. The ballooning crossing was confirmed by direct shooting at beta_p,crit (unstable surfaces present) and at 0.97 beta_p,crit (none).

## Validation

- **(a) s-alpha boundary.** My shooting code gives alpha_crit(s = 1) = 0.6094 at th_max = 40 pi and 0.6090 at 80 pi. At s = 0.5 it gives 0.3877. Version 1 said this "agrees with" Connor, Hastie and Taylor (1978) at "about 0.5". That was a loose reading, and Module 13b (below) checks it properly: 0.609 at s = 1 is confirmed, and CHT's "roughly 0.5" is a whole-curve summary, not the value at s = 1. Doubling th_max moves alpha_crit by less than 0.1 percent for s >= 0.5 and by 0.5 percent at s = 0.2. At s = 0 the solution stays stable up to alpha = 3, which is the known low-shear stable channel.
- **(b) q and shear.** I re-traced the saved Module 2 npz with the Module 3 spline field class. q matches Module 2's q profile to a maximum relative error of 4e-16 for psiN <= 0.95 (q95 = 2.72584 for delta +0.33 and 2.29727 for delta -0.33, both identical to Module 2). d ln q / d psiN agrees to 1e-8.
- **(c1) Cylinder.** For an analytic screw pinch in force balance (q = 0.9(1 + 2r^2), p = p0(1 - r^2)^2, B_z from force balance), the Landreman and Jorge formula with cylinder metric matches the Suydam hand formula to 1.8e-5 in D_M over a range of D_S from -1.21 to 0.24. Examples: D_M = 0.047058 vs D_S = 0.047058 at r = 0.3, and 0.17528 vs 0.17528 at r = 0.6. The geodesic term vanishes, as it should.
- **(c2) Large-aspect-ratio torus.** For a circular GS equilibrium with R0/a = 30 (beta_p 0.3, q 1.32 to 2.26), the full toroidal code is within 0.0019 (median 0.0006) of the circular Mercier hand formula, i.e. Suydam with p' multiplied by (1 - q^2). At psiN 0.25 the code gives 0.2544, the hand formula 0.2557 and pure Suydam 0.2441, so the code captures the toroidal (1 - q^2) shift.
- **Convergence.** D_M changes by less than 2e-4 between grids of 193, 257 and 385 points and between 256, 512 and 1024 poloidal points (e.g. -0.51687 vs -0.51677 at psiN 0.1 for delta +0.33).

## Observed results

Baseline, beta_p = 0.65, beta_N = 1.94 for both shapes (the shapes share Ip, a and B0):

| | delta +0.33 | delta -0.33 |
|---|---|---|
| q = 1 surface at psiN | 0.21 | 0.20 |
| Mercier unstable (D_M < 0), psiN range | 0.05 to 0.17 | 0.05 to 0.35 |
| s-alpha unstable by direct shooting, psiN range | 0.05 to 0.60 | 0.05 to 0.63 |
| max alpha / alpha_crit, at psiN | 1.61 at 0.29 | 1.68 at 0.29 |
| D_M at psiN 0.3 | 0.225 | -0.129 |

Beta scan at Ip = 15 MA:

| | delta +0.33 | delta -0.33 |
|---|---|---|
| s-alpha first crossing, beta_p,crit | 0.278 | 0.266 |
| s-alpha critical beta_N | 0.83 | 0.79 |
| first surface to cross (psiN, s, alpha) | 0.33, 0.34, 0.34 | 0.06, 0.031, 0.164 |
| q0 at the crossing | 1.12 | 1.12 |
| same, with r_eq instead of midplane r: beta_N,crit | 1.15 | 1.23 |
| Mercier onset beta_N | 1.12 (at psiN 0.05, q0 = 1.047) | none found: D_M < 0 near the axis at every beta_p scanned (0.05 to 3.2) |

- Magnetic well at beta_p = 0.01: d2V/dpsi_t^2 at psiN 0.05 is -0.159 m^3/(Wb/rad)^2 for delta +0.33 (a well) and +0.079 for delta -0.33 (a hill). D_M at psiN 0.05 is +2.22 and -6.50 respectively.
- Above beta_N of about 3, max alpha / alpha_crit falls again, from 1.79 at beta_N 2.98 to 1.17 at beta_N 9.5 for delta +0.33. This happens because the shear on the steep-gradient surfaces rises as q0 drops.

## Interpretation

- **Mercier.** For delta +0.33, the Mercier-unstable region sits inside the q = 1 surface. This is what the circular (1 - q^2) term predicts: interchange is destabilized where q < 1. The scan backs this up, because Mercier failure starts when q0 drops to about 1.05. Negative triangularity is worse. Its near-axis surfaces have a magnetic hill instead of a well, so with very low central shear the pressure gradient wins even at q0 of about 1.3 and very low beta. This matches the general picture that positive triangularity deepens the magnetic well. For these profiles, the q0 < 1 Module 2 equilibria are Mercier unstable in the core in both shapes.
- **Ballooning.** Under the circular s-alpha model, both equilibria are past the first-stability boundary over roughly the inner 60 percent of the poloidal flux at beta_N 1.94. The critical beta_N (0.79 to 0.83, or 1.15 to 1.23 with r_eq) is well below the Troyon value of about 2.8 (Troyon et al. 1984). I do not read this as "ITER is ballooning unstable". The s-alpha model is a large-aspect-ratio, circular-surface model that leaves out elongation and the poloidal variation of B, and elongation is known to be stabilizing. The 30 to 50 percent change from simply redefining r shows how model-dependent the absolute number is. In addition, these profiles are strongly peaked (p ~ (1 - psiN)^2 with low central shear), which puts the steepest gradient where the shear is smallest.
- **Triangularity comparison.** In the s-alpha model the two shapes behave almost the same (critical beta_N 0.79 vs 0.83), but the cause differs. delta -0.33 first crosses at very low shear near the axis (psiN 0.06), while delta +0.33 crosses at mid-radius (psiN 0.33). The clear difference between the shapes appears in Mercier, through the magnetic well.

## Limitations

- s-alpha is a circular, large-aspect-ratio, shifted-circle model. A shaped-geometry ballooning calculation (the full ballooning equation on the real flux surfaces, or a Miller local equilibrium) would be the next step and would likely raise the critical beta.
- Both criteria are local (Mercier and infinite-n ballooning). Global low-n kinks, the n = 1 internal kink that q0 < 1 implies, and wall stabilization are not studied. Troyon's limit comes from low-n external kink and ballooning optimization, so it is not a like-for-like comparison.
- The beta scan holds the profile shapes and Ip fixed, so q0 drops as beta rises. It is not a scan at fixed q profile.
- D_M is normalized by the shear, so it diverges near the axis where s goes to 0. Values below -1.6 (Fig. 2) and -3 (Fig. 3) are clipped. The boundary table starts at s = 0.005.
- Fixed-boundary equilibria with no separatrix: nothing here applies to the pedestal or edge.

## Files

- `src/ballooning.py`: s-alpha shooting
- `src/run_boundary.py` and `src/run_boundary_lows.py`: boundary table
- `src/mhd_local.py`: surface integrals, Mercier, s and alpha
- `src/validate.py`: checks (b), (c1) and (c2)
- `src/run_main.py`: baseline and high-beta scan
- `src/run_crit.py`: critical beta and convergence
- `src/make_figs.py` and `src/make_results.py`: figures and results file
- `src/gs_solver.py` and `src/field.py`: Module 2 solver and Module 3 field class
- `out/results.json`, `out/fig1_s_alpha.png`, `out/fig2_mercier.png`, `out/fig3_beta_scan.png`

## References

- Bauer, Betancourt and Garabedian (1984), *A Computational Method in Plasma Physics*, Springer.
- Connor, Hastie and Taylor (1978), Phys. Rev. Lett. 40, 396.
- Glasser, Greene and Johnson (1975), Phys. Fluids 18, 875.
- Greene and Johnson (1962), Phys. Fluids 5, 510.
- Landreman and Jorge (2020), J. Plasma Phys. 86, 905860510.
- Mercier (1960), Nucl. Fusion Suppl. Pt 2, 801.
- Suydam (1958), Proc. 2nd UN Conf. Peaceful Uses of Atomic Energy 31, 157.
- Troyon et al. (1984), Plasma Phys. Control. Fusion 26, 209.


# Module 13b additions (version 2)

## 13b.1 Which s-alpha number is right: 0.609 or "about 0.5"?

**What I checked.** The equation, the boundary condition and the marginal criterion, against sources I opened, plus a second, independent numerical method.

- **Equation.** Connor, Hastie and Taylor (1978, eq. 10), read from the paper itself (copy on the UCSD Physics 218b course page): d/dth[(1 + (s th - alpha sin th)^2) dF/dth] + alpha [cos th + sin th (s th - alpha sin th)] F = 0, with s = d ln q / d ln r and alpha = -(2 R q^2 / B^2) dp/dr. This is the equation in `ballooning.py`, term for term. Their B^2 is in units where the magnetic pressure is B^2/2, so their alpha is the same as my alpha = -2 mu0 R q^2 (dp/dr)/B^2.
- **Boundary condition and criterion.** CHT integrate with F -> 0 as |th| -> infinity, which they note is "numerically equivalent to selecting only the small asymptotic solution". My code shoots the even solution (F(0) = 1, F'(0) = 0) and calls a case unstable if it crosses zero, or if its large-th limit F + th F' is negative. For the even, th0 = 0 mode these are the same marginal point: a bounded decaying marginal solution exists exactly where the even solution's first zero moves in from infinity.
- **What CHT actually say.** Their text says the critical gradient is "rather insensitive to shear" and that "over most of the range it is roughly dp/dr ~ 0.25 B0^2/Rq^2", which is alpha of about 0.5. That is a summary of the whole curve in their Fig. 1, not a value at s = 1. I could not read numbers off their Fig. 1 from the text copy, so I do not quote any.
- **Independent check.** I discretized the same equation with second-order finite differences on a box -L < th < L with F = 0 at both ends and found where the lowest eigenvalue crosses zero (`src/check_fd.py`). A finite box can only stabilize, so these values should approach the true one from above as L grows.

**Observed numbers.**

| s | shooting (th_max 40 pi) | finite difference, L = 10 pi | L = 20 pi | L = 40 pi |
|---|---|---|---|---|
| 0.5 | 0.3877 | 0.3964 | 0.3914 | 0.3890 |
| 1.0 | 0.6094 | 0.6181 | 0.6133 | 0.6109 |
| 2.0 | (table) 1.1723 | 1.1830 | 1.1770 | 1.1741 |

The finite-difference gap to the shooting value shrinks by more than half each time L doubles (0.0087, 0.0039, 0.0015 at s = 1), so the two methods converge on the same answer.

**Published comparison points.**
- Beyer, ITER education lecture on ideal MHD stability: first stability region "alpha < 0.6 s", with alpha = -R q^2 d(beta)/dr (the same alpha). At s = 1 that gives 0.6; my 0.609 sits 1.5 percent above it, and at s = 2 my 1.172 sits 2 percent below 1.2.
- Taylor and Newton (2015) lecture notes, Sec. 28 (seen as a search excerpt): "over a range of s, alpha(s) ~ 1/3". My curve sits at 0.30 to 0.36 for s = 0.15 to 0.4, which is this plateau.

**Verdict.** alpha_crit(s = 1) = 0.609 is right. The "about 0.5" is CHT's rough description of the full curve between low and moderate shear, and my curve crosses 0.5 near s = 0.78. Version 1 of this writeup should not have called 0.609 at s = 1 an agreement with "about 0.5"; the correction is above in Validation (a). Nothing downstream changes, because every result used the shooting table, not the 0.5 figure. Fig. 4 shows the check.

## 13b.2 Re-solving with q0 above 1

**Setup.** Same solver (`gs_solver.py`, 257 grid points), same boundary (R0 6.2 m, a 2.0 m, kappa 1.7, delta +/-0.33, B0 5.3 T), same Ip 15 MA and beta_p 0.65, same pressure shape p' ~ (1 - psiN). Only the current shape changes, from FF' ~ (1 - psiN^2) to the broader, slightly hollow FF' ~ (psiN^2 - 0.1)(1 - psiN^4). I picked it from a short survey (`try_q0*.py`): (1 - psiN^4) and (1 - psiN^8) only raised q0 to 0.92 to 0.96, (0.2 + psiN^2)(1 - psiN^4) to 1.01 to 1.03, and (psiN^2 - 0.1)(1 - psiN^4) was the mildest choice that gave q0 above 1.1 in both shapes with q still rising monotonically outward. Pushing further, (psiN^2 - 0.4)(1 - psiN^4), gave no converged equilibrium.

**Beta scan definition.** With a hollow FF', holding FF' fixed while lowering beta_p makes the current itself hollow (I tried it: q0 jumped to 2.6 to 10 and several equilibria did not converge). So this scan instead holds the baseline current-density shape fixed, J ~ a_p R0^2 (1 - psiN) + c_F fF(psiN), and moves the share carried by p' with beta_p. q0 then drifts only from 1.36 (beta_p 0.05) to 1.11 (beta_p 0.65) for delta +0.33. This is not the same scan as Module 13 (which held FF' fixed and let q0 fall), so the critical beta_N values are not a like-for-like comparison. Above beta_p of about 0.75 this family breaks down (F^2 < 0 or no convergence for beta_p 0.80 to 1.05); I only use converged equilibria.

**Observed results at beta_p = 0.65 (beta_N 1.94 for both).**

| | delta +0.33, Module 2 | delta +0.33, new | delta -0.33, Module 2 | delta -0.33, new |
|---|---|---|---|---|
| q0 | 0.875 | 1.107 | 0.892 | 1.144 |
| q95 | 2.726 | 2.709 | 2.297 | 2.299 |
| li(3) | 0.834 | 0.608 | 0.847 | 0.633 |
| Mercier unstable (D_M < 0), psiN | 0.05 to 0.17 | none (min D_M +0.263 at psiN 0.94) | 0.05 to 0.35 | 0.05 to 0.28 (min D_M -1.93 at 0.05) |
| s-alpha unstable by direct shooting, psiN | 0.05 to 0.60 | 0.05 to 0.82 | 0.05 to 0.63 | 0.05 to 0.82 |
| max alpha / alpha_crit (at psiN) | 1.61 (0.29) | 2.54 (0.37) | 1.68 (0.29) | 2.72 (0.36) |

Fig. 5 compares the q, D_M and alpha/alpha_crit profiles of the old and new equilibria.

**Critical beta from the new scan (Ip 15 MA, first surface in 0.05 <= psiN <= 0.95).**

| | delta +0.33 | delta -0.33 |
|---|---|---|
| s-alpha crossing, beta_p,crit / beta_N,crit (midplane r) | 0.195 / 0.58 | 0.200 / 0.60 |
| first surface (psiN, s, alpha), q0 there | 0.37, 0.45, 0.37, q0 1.30 | 0.39, 0.38, 0.35, q0 1.28 |
| direct shooting at crit / at 0.97 crit | 8 unstable surfaces (psiN 0.34 to 0.41) / none | 3 (psiN 0.38 to 0.40) / none |
| same with r_eq: beta_N,crit | 0.76 (shooting at crit found 0 unstable surfaces, so this one sits within the table-interpolation tolerance) | 0.80 |
| Mercier onset | none among converged cases up to beta_N 2.24 (q0 1.07); D_M < 0 at psiN 0.05 at beta_N 3.28 (q0 0.80). Onset is between these. | beta_p 0.10, beta_N 0.30 (psiN 0.05); stable at beta_N 0.15 |
| Module 13 (v1) values for comparison | s-alpha 0.83, Mercier 1.12 | s-alpha 0.79, Mercier: unstable at every beta_p |

## 13b.3 Interpretation

- **Mercier.** For delta +0.33, raising q0 above 1 removes the core interchange instability completely: D_M is positive on every surface, and in the scan it stays positive until the family's q0 has fallen below 1 again. That fits the Module 13 reading that the instability came from the q < 1 region (the circular-limit (1 - q^2) factor). For delta -0.33 it shrinks but does not go away: the unstable band narrows from psiN 0.05 to 0.35 down to 0.05 to 0.28, but D_M at psiN 0.05 is still -1.93, and onset happens at beta_N 0.30 even with q0 near 1.3. That points to the magnetic hill near the axis in the negative-triangularity shape (seen in Module 13 at beta_p 0.01), which raising q0 does not fix. Mercier is a necessary condition for interchange, so this says the delta -0.33 core with this peaked pressure profile is unstable, not just "marginal".
- **Ballooning got worse, not better.** This was not what I expected going in. In the s-alpha model, alpha scales as q^2 dp/dr, and the broader current raised q by 20 to 40 percent across the core (q at psiN 0.4 went from about 1.15 to 1.6) with the same pressure profile. That roughly doubles alpha while s barely changes, so max alpha/alpha_crit rose from about 1.6 to about 2.6 and the critical beta_N fell from about 0.8 to about 0.6. The cure for Mercier (higher q0) works against s-alpha ballooning at fixed pressure shape. Real ITER scenarios avoid this with a broader pressure profile (lower dp/dr at mid-radius) and an H-mode pedestal, and the shaped-geometry stabilization that s-alpha leaves out.
- **What has not changed.** All the caveats from the Limitations section still hold. The s-alpha critical beta_N (0.6 here) is far below the Troyon value of about 2.8 because the circular, large-aspect-ratio model leaves out elongation and because the profiles are peaked, not because ITER is predicted to be ballooning unstable at beta_N 0.6.

## 13b.4 Added limitations

- The q0 > 1 equilibrium uses a slightly hollow FF' that I picked by hand; I tested only one family. A different broadening (for example one that also broadens p') would give different numbers.
- The 13b beta scan holds the current shape fixed rather than FF', so its critical beta_N is not directly comparable with Module 13's.
- The delta +0.33 Mercier onset is bracketed, not pinned, because the profile family has no valid equilibrium for beta_p 0.80 to 1.05.

## 13b.5 Added files

- `src/check_fd.py`, `out/check_fd.json`: finite-difference check of the s-alpha boundary
- `src/try_q0.py`, `src/try_q0b.py`, `src/try_q0c.py`, `src/try_h.py`: current-profile survey
- `src/run_q0.py`, `out/q0_pos_H0.10.json`, `out/q0_neg_H0.10.json`, `out/q0prof_*_H0.10.npz`: q0 > 1 baseline, scan and critical beta
- `src/mercier_pos_scan.py`, `out/mercier_pos_fine.json`: Mercier bracket for delta +0.33
- `src/make_figs_b.py`, `src/make_results_b.py`; `out/fig4_salpha_check.png`, `out/fig5_q0_above_1.png`, `out/results_v2.json`

## 13b.6 Added references (all opened)

- Connor, Hastie and Taylor (1978), Phys. Rev. Lett. 40, 396 (read from the copy on the UCSD Physics 218b course site).
- P. Beyer, "Ideal MHD stability theory and tokamak operational limits", ITER education lecture (iter.org).
- J. B. Taylor and S. L. Newton (2015), "Special topics in plasma confinement", J. Plasma Phys. lecture notes, Sec. 28 (search excerpt only).
