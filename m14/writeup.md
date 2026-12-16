# Module 14: Tearing modes in a cylindrical model of the Module 2 equilibrium

Manav S. Thompson, fusion portfolio, Module 14

## Question

Is the Module 2 ITER-like equilibrium (q0 = 0.875, q95 = 2.726, q_edge = 3.36) classically unstable to the m/n = 2/1 and 3/2 tearing modes, how does that depend on how peaked the current is, and if the 2/1 mode grows, roughly how wide would its magnetic island get?

## Method

**Outer region equation.** In a large aspect ratio, zero beta cylinder, the perturbed helical flux psi1(r) away from the rational surface obeys the Newcomb-type outer equation (Newcomb 1960; Furth, Killeen and Rosenbluth 1963; Wesson, Tokamaks, ch. 6):

psi'' + psi'/r - (m^2/r^2) psi - K(r) psi = 0, with K = (q/r) J'(r) / (1 - n q/m) and J = (1/r) d(r^2/q)/dr = mu0 R0 j_z / B0.

Radius is normalized to the plasma radius a. On the inside, psi ~ r^m at the axis. On the outside, the plasma meets a current-free vacuum region with either no wall (psi ~ r^-m) or an ideal conducting wall at r = b (psi(b) = 0). I used b = 1.0a (a wall right at the plasma edge), b = 1.2a and no wall. If the edge current is not zero, the jump it causes in psi' at r = a is included. The stability index is

Delta' r_s = r_s [psi'/psi](r_s + eps) - r_s [psi'/psi](r_s - eps), with eps -> 0.

Both sides have a logarithmic singularity at r_s that cancels in the jump, but the leftover error shrinks only like eps ln eps. So I compute Delta'(eps) at eps = 1e-3 to 1e-5 and fit Delta' = D0 + c1 eps ln eps + c2 eps, taking D0 as the answer. The integrator is adaptive DOP853 (rtol 1e-11). A separate fixed-grid RK4 integrator is used for the grid convergence check.

**Mapping Module 2 to a cylinder.** I regenerated the Module 2 delta = +0.33 equilibrium with the Module 2 solver (10.5 s). Each flux surface gets the area-equivalent radius rho = sqrt(A(psi)/A_edge), with a_eff = 2.59 m. A shaped plasma cannot be represented exactly in a cylinder, so I built three cylinders and treat the spread between them as the main uncertainty:

- **A (keeps q):** the cylinder uses the Module 2 q(rho) directly (8th-order fit in rho^2, q residual 3e-5 rms). The current then comes from the cylindrical Ampere law. Because elongation makes the real q rise steeply near the edge, the implied cylindrical current goes negative for rho > 0.82 (j(a)/j(0) = -0.38). That is an artifact of the mapping, not something in the real plasma.
- **B (keeps current shape):** the cylinder uses the true Module 2 enclosed-current shape I(rho)/Ip, which is positive everywhere and zero at the edge. It is scaled so that q matches q95 = 2.726 at the 95% flux surface. This gives q0 = 1.35 and q_edge = 2.99.
- **W (Wesson equivalent):** j = j0 (1 - r^2)^nu (Wesson 1978) with the same q0 = 0.875 and q_edge = 3.36, so nu = q_edge/q0 - 1 = 2.84.

**Island growth.** I used Rutherford (1973) growth, dw/dt = 1.22 (eta/mu0) Delta'(w). The coefficient 1.22 is the value commonly used after White, Monticello, Rosenbluth and Waddell (1977). Model used here: Delta'(w) = Delta'(0) - alpha w. To get alpha, I first computed a crude finite-island Delta'(w) as the log-derivative jump measured at r_s +/- w/2, i.e. the same calculation with eps = w/2. Then I fit a straight line through Delta'(0) over w/a <= 0.06. Saturation is at w_sat = Delta'(0)/alpha, and w(t) = w_sat - (w_sat - w0) exp(-t/tau) with tau = mu0/(1.22 eta alpha). For resistivity I used the Spitzer-type eta = 1.65e-9 ln(Lambda)/Te[keV]^1.5 Ohm m (Wesson, Tokamaks), with an assumed Te = 5 keV at q = 2 and ln(Lambda) = 17, which gives eta = 2.5e-9 Ohm m. Te only sets the time scale, not w_sat.

## Validation

1. **Exact benchmark.** For a flat current core (q = q_c inside r1) with no current outside it, the outer equation can be solved exactly with power laws. My derivation, written in the code as `step_analytic`, gives the no-wall 2/1 result Delta' r_s = 4(2x^2 - 1)/(1 - x^2)^2 with x^2 = q_c/2. That matches the large-wall step-profile formula in the UW-Madison "Classic Problems in MHD" lecture 27 notes (eq. 27.35), which builds on the Furth, Killeen and Rosenbluth (1963) tearing analysis. I smoothed the step over a width of 0.001a and ran it through the general solver for six cases (2/1 and 3/2, positive and negative Delta', with and without a wall). Observed: all six agree with the exact values to within 3.4e-4 relative error. Examples: 5.0006 vs 5.0000 (2/1, q_c = 1.2, r1 = 0.5, no wall), 4.1603 vs 4.1597 (same case, wall at a), 21.436 vs 21.429 (3/2), -1.3222 vs -1.3223 (2/1, q_c = 0.9).
2. **Convergence.** The error against the exact step result falls from 0.59 to 1.8e-4 as the smoothing width goes from 0.03a to 0.0003a (Fig. 1b). For a smooth profile (Wesson nu = 2, q_a = 3.36, 2/1), raw Delta'(eps) approaches the extrapolated value 6.7187 slowly, reaching 6.7138 at eps = 3e-6, as the eps ln eps form predicts. Fixed-grid RK4 converges to the adaptive result at fourth order: the error is 1.3e-1 at N = 50 points per side and 1e-8 at N = 3200 (Fig. 1c). Changing the order of the Module 2 fit from 6 to 10 moves Delta' r_s(2/1) between 9.48 and 9.54.
3. **Published stability trend.** The brief expected the Wesson family to show "2/1 unstable for peaked current, stabilized as profile broadens". **My calculation shows the opposite trend at fixed q_a.** I trust the code here because it reproduces the exact step result above, which has the same direction: Delta' > 0 needs q_c > 1 (Fig. 1a). Along the Wesson family, Delta' r_s(2/1) falls steadily as the current peaks (as q0 drops). This matches the standard cylindrical picture (Furth, Rutherford and Selberg 1973; Wesson 1978) that m = 2 tearing stability needs a fairly peaked current, so that the q = 2 surface sits where the current gradient is small. I did not reproduce a specific number from those papers, so this check is qualitative.

## Observed results

**Wesson scan at q_a = 3.36 (Fig. 2c):**
- **2/1 mode.** Delta' r_s(2/1) goes from about 11.5 at q0 = 1.87 down to -1.36 at q0 = 0.48. The 2/1 mode becomes marginal (Delta' = 0) at q0 = 0.586 (nu = 4.73) with no wall, 0.640 with a wall at 1.2a, and 0.717 with a wall at a.
- **3/2 mode.** It becomes marginal at q0 = 0.92 to 0.94, depending on the wall.
- **At q_a = 3.0:** the 2/1 mode becomes marginal at q0 = 0.581 (no wall) and 0.756 (wall at a).

**The three Module 2 cylinders (Delta' r_s):**

| Mapping | r_s(2/1) | 2/1 no wall | 2/1 wall 1.2a | 2/1 wall at a | r_s(3/2) | 3/2 no wall | 3/2 wall at a |
|---|---|---|---|---|---|---|---|
| A (keeps q) | 0.851 | 9.54 | 8.22 | 6.07 | 0.718 | 1.33 | 0.98 |
| B (keeps current shape) | 0.747 | 10.02 | 9.84 | 9.48 | 0.411 | 2.42 | 2.42 |
| W (Wesson nu = 2.84) | 0.757 | 3.74 | 3.24 | 2.42 | 0.609 | -0.33 | -0.46 |

**Island saturation, 2/1 (Fig. 3):**
- **Linear-model w_sat.** It ranges from 8.0 to 17.1 cm in area-equivalent radius, i.e. w/a_eff = 0.031 to 0.066. By case: A 17.1 / 8.0 cm, B 12.7 / 11.5 cm, W 15.3 / 8.2 cm (no wall / wall at a).
- **Growth times.** The e-folding time to saturation is tau = 10 to 33 s.
- **Zero crossing of the computed Delta'(w).** This crossing, the "full curve" estimate, is at 6.2 to 25.7 cm in five of the six cases. For mapping A with no wall, the computed Delta'(w) never crosses zero before the island reaches the plasma edge. In that case the negative-edge-current artifact keeps Delta'(w) at about 2.

## Interpretation

- **2/1 is classically unstable in all three cylinders.** The Module 2 current (q0 = 0.875) is not peaked enough to stabilize it. The closest smooth match (W) needs q0 below about 0.59 to 0.72 to reach Delta' <= 0. Even the most favorable mapping and wall leave Delta' r_s around 2.4.
- **3/2 is near marginal.** It is unstable in A and B and slightly stable in W. Its sign depends on the mapping, so this model cannot decide it.
- **The size of Delta' is mapping-dependent, not just the sign.** A and B give Delta' r_s near 10 for different reasons: A from the artificial negative edge current, B from its broad current and q0 > 1. W gives 3.7. The real shaped plasma probably lies between these, but this model cannot say where.
- **A wall helps most when the surface is close to it.** The conducting wall stabilizes most strongly when the rational surface is near the edge: mapping A with r_s = 0.85 drops from 9.5 to 6.1, while mapping B with r_s = 0.75 only drops from 10.0 to 9.5.
- **Island width (estimate).** If the 2/1 mode were driven only by classical Delta', the island would saturate at roughly 8 to 17 cm (about 3 to 7% of the minor radius) over tens of seconds. A 2/1 island that size is a serious confinement and locking concern, which is consistent with 2/1 tearing being a known disruption precursor. **This is a rough estimate, not a prediction for ITER.**

## Limitations

- Cylindrical, zero-beta, large-aspect-ratio model. There is no toroidal coupling between harmonics and no shaping in the stability calculation. Shaping only enters through the mapping, and the three mappings disagree by up to a factor of about 2.7 in Delta'.
- Mapping A has a negative edge current that the real equilibrium does not have. Mapping B changes q0 from 0.875 to 1.35.
- The Delta'(w) "jump across the island" model is crude. Delta'(w) has w ln w terms near w = 0 (see, for example, Teng et al. 2016), so a straight-line fit depends on the fit range. A fully nonlinear saturation calculation, such as White et al. (1977), would be needed for a real number.
- Classical tearing only. There are no bootstrap-current (neoclassical tearing) terms, polarization or curvature terms, rotation or error-field locking, sawteeth, or q = 1 effects. For ITER, neoclassical drive is expected to matter more than classical Delta'.
- Te = 5 keV at q = 2 is assumed, not taken from Module 2. It only changes the time axis.
- Island widths are in area-equivalent radius (a_eff = 2.59 m). On the outboard midplane the width in R would be smaller, roughly by the ratio of minor radius to a_eff (2.0/2.59), but I did not compute this exactly.

## References

- Furth H.P., Killeen J., Rosenbluth M.N. 1963, Phys. Fluids 6, 459.
- Furth H.P., Rutherford P.H., Selberg H. 1973, Phys. Fluids 16, 1054.
- Newcomb W.A. 1960, Ann. Phys. 10, 232.
- Rutherford P.H. 1973, Phys. Fluids 16, 1903.
- Teng Q., Ferraro N., Gates D.A., Jardin S.C., White R.B. 2016, PPPL-5321 (nonlinear asymmetric tearing mode evolution in cylindrical geometry).
- Wesson J.A. 1978, Nucl. Fusion 18, 87.
- Wesson J. 2011, Tokamaks, 4th ed., Oxford University Press.
- White R.B., Monticello D.A., Rosenbluth M.N., Waddell B.V. 1977, Phys. Fluids 20, 800.
- UW-Madison, "Classic Problems in MHD", lecture 27 (Furth, Killeen and Rosenbluth: tearing modes), online notes, used only as a cross-check of the step-profile formula.

## Files

- Code (`src/`): `tearing.py` (solver), `map_m2.py` and `map_m2_current.py` (Module 2 mapping), `m2profile.py`, `run_study.py`, `make_results.py`, `make_figs.py`.
- Outputs (`out/`): `results.json`, `study.json`, and figures `fig1_validation.png`, `fig2_delta_prime_scan.png`, `fig3_island_saturation.png`.
- Compute: study 113 s plus equilibrium 10.5 s.
