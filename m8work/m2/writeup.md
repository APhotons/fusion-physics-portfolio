# Module 2: Grad-Shafranov equilibria and plasma shaping

Manav S. Thompson

## Question

At fixed plasma current, how do elongation κ and triangularity δ change the safety factor q of a tokamak, and how well does the standard engineering formula for q95 capture this?

## Method

I wrote a Grad-Shafranov solver from scratch. It finds the poloidal flux ψ from Δ\*ψ = −μ0 R² p'(ψ) − F F'(ψ) on a rectangular (R, Z) grid, with ψ = 0 on a Miller boundary R = R0 + a cos(θ + arcsin(δ) sin θ), Z = κ a sin θ. Where a 5-point stencil arm crosses the boundary it is shortened to end exactly on it (Shortley-Weller), which keeps the scheme second order. The sparse matrix is factored once and reused. Profiles are p' ∝ (1 − ψN) and FF' ∝ (1 − ψN²), with amplitudes reset each Picard iteration to hold Ip = 15 MA and βp = 0.65 (47 iterations for the base case). q comes from the field-line integral q = (F/2π) ∮ dl / (R |∇ψ|) on traced flux surfaces.

The ITER-like base case uses R0 = 6.2 m, a = 2.0 m, B0 = 5.3 T, κ = 1.7, δ = 0.33. I chose the profile shapes so that li(3) and q0 come out ITER-like; they are assumptions, not fits to data.

## Validation

Test case: the Cerfon and Freidberg (2010) Solov'ev solution with an ITER-like shape (ε = 0.32, κ = 1.7, δ = 0.33, A = −0.155), solved on its own boundary. Error is |ψ_num − ψ_exact| / |ψ_axis|.

- 129 × 206 grid (h = 3.6 cm): max error 1.8e-6, RMS 9.9e-7, far below the 1% target.
- Nine grids from h = 28 cm to 0.8 cm: fitted convergence order 2.02 (max and RMS), as expected.
- Axis position off by 0.9 μm; q from the numerical ψ matches q from the exact ψ to 3.5e-5; q0 = 1.68698 matches the exact on-axis value.
- Ampère's law check (∮ Bp dl / μ0 vs Ip): 4.7e-5.
- ITER-like case: no quoted number changes by more than 6.2e-5 between 257 and 385 grid points in R.

## Results

| Quantity | δ = +0.33 (base) | δ = −0.33 |
|---|---|---|
| q0 | 0.88 | 0.89 |
| q95 | 2.73 | 2.30 |
| q edge (ψN = 1) | 3.36 | 2.63 |
| Magnetic axis R | 6.426 m | 6.550 m |
| Axis shift from R0 | 22.6 cm (0.113 a) | 35.0 cm |
| Axis shift from area centroid | 39.0 cm | 18.6 cm |
| κ95, δ95 | 1.65, 0.28 | 1.67, −0.30 |
| βp, βt, βN | 0.65, 2.74%, 1.94 | 0.65, 2.74%, 1.94 |
| li(3) | 0.83 | 0.85 |
| Engineering q95, boundary κ and δ | 3.00 | 3.17 |
| Engineering q95, solver κ95 and δ95 | 2.77 | 2.98 |

Scans at fixed Ip, B0, βp and profile shapes:

- κ from 1.0 to 2.0 (δ = 0.33): q95 rises from 1.34 to 3.59 (factor 2.69), q edge from 1.52 to 4.72, q0 from 0.52 to 1.05; li(3) falls from 0.91 to 0.78.
- δ from −0.4 to 0.6 (κ = 1.7): q95 rises from 2.28 to 2.98, q edge from 2.63 to 4.51.
- Solver q95 divided by the formula, using boundary κ and δ: 0.90 to 0.92 over the κ scan (mean deviation 9.4%), 0.84 to 0.94 for δ ≥ 0 (9.9%). Using the solver's κ95 and δ95: 0.92 to 1.03 over the κ scan (mean 4.3%, worst 7.8% at κ = 1), 0.95 to 1.00 for δ ≥ 0 (mean 2.0%). At δ = −0.4 the formula gives 3.43 and the solver 2.28 (ratio 0.66).

## Interpretation

Elongation is the strongest lever: a longer perimeter carrying the same current means a weaker poloidal field, so field lines wind more slowly. The engineering formula works well once it is given the 95% surface shape instead of the boundary, because shaping fades toward the core (a 1.7 / 0.33 boundary gives a 1.65 / 0.28 surface at ψN = 0.95). ITER's quoted 1.7 / 0.33 are 95%-surface values for a diverted plasma with a more strongly shaped separatrix (about 1.85 / 0.49), which likely explains why my base case gives 2.73 rather than ITER's design value of 3.

The δ = ±0.33 shapes are mirror images with identical perimeter and area, yet q95 drops 15.7% at negative δ. My reading: q weights each piece of a field line's path by B_tor / (R B_pol), and B_tor ∝ 1/R, so the inboard side counts most. Positive δ pulls the top and bottom of the plasma inward, raising q; negative δ pushes them outward, lowering it. The formula's (1 + 2δ² − 1.2δ³) factor was built for positive δ and gets this direction wrong for δ < 0. Which shape has the larger Shafranov shift depends on the reference point, since much of the difference is the shape's own asymmetry.

## Limitations

- Fixed boundary with no X-point. In a diverted plasma q diverges at the separatrix, so my q95 and edge q are both low.
- Simple polynomial profiles with no pedestal or bootstrap current. Holding βp fixed lets βt range from 2.2% to 5.1% across the κ scan.
- No stability analysis: q95 below 2 (κ ≤ 1.3 here) would be kink-unstable in a real device, and vertical stability is not checked.
- Only up-down symmetric shapes.

## Next steps

- Free-boundary solve with coil currents, to get a real separatrix and compare q95 directly with ITER's 3.
- Pedestal and bootstrap-current profiles tuned to a published ITER scenario.
- Ideal-MHD stability checks (Mercier, ballooning) for the positive vs negative triangularity pair.
