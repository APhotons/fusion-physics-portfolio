# Module 8: Bootstrap current and q profile from the Module 2 equilibria

Manav S. Thompson

Version 2. Adds a self-consistent equilibrium (bootstrap current fed back into the Grad-Shafranov solve) and replaces the unsourced rule-of-thumb coefficient with sourced ones.

## Question

How much of the 15 MA in my ITER-like Grad-Shafranov equilibrium could the plasma drive by itself through the bootstrap current, where does that current sit, and how does the bootstrap fraction grow with poloidal beta?

## Method

I reused the Module 2 fixed-boundary solver (gs_solver.py) unchanged: ITER-like Miller boundary with R0 = 6.2 m, a = 2.0 m, B0 = 5.3 T, κ = 1.7, δ = 0.33, Ip = 15 MA, βp = 0.65, p' ∝ (1 − ψN), FF' ∝ (1 − ψN²), 257 grid points in R. New code is in bootstrap.py and run_m8.py.

Flux-surface averages. I traced 240 surfaces (midpoints in ψN) with 512 rays each, using the Module 2 tracer. The average is ⟨A⟩ = ∮ A dl/Bp / ∮ dl/Bp, and along a ray dl/Bp = R r dθ / |∂ψ/∂r|. From this I get q, ⟨B²⟩, ⟨1/R²⟩, B_max and dV/dψ on each surface.

Trapped fraction. I used the exact formula

f_t = 1 − (3/4) ⟨B²⟩ ∫₀^{1/B_max} λ dλ / ⟨√(1 − λB)⟩,

with 256-point Gauss-Legendre quadrature after substituting λ = (1 − s²)/B_max, which clusters points where ⟨√(1 − λB)⟩ has a square-root corner. I compared it with 1.46 √ε, where ε = (R_max − R_min)/(R_max + R_min) of each surface.

Bootstrap current. I used Sauter, Angioni and Lin-Liu, Phys. Plasmas 6, 2834 (1999), with the erratum in Phys. Plasmas 9, 5140 (2002):

⟨j_bs·B⟩ = −F p_e [ L31 (p/p_e) ∂ln p/∂ψ + L32 ∂ln T_e/∂ψ + L34 α ((1 − R_pe)/R_pe) ∂ln T_i/∂ψ ],

with the collisionless (ν* = 0) coefficients as the main result. Assumptions: T_e = T_i, n_e = n_i, Z_eff = 1, so p_e = p/2 and R_pe = 1/2. The pressure is the equilibrium's own p(ψN) ∝ (1 − ψN)². The density shape is my choice: n = n0 (1 − 0.3 ψN²) with n0 = 1.0 × 10²⁰ m⁻³, and T = p / (2n), so temperature carries most of the gradient. Gradients are taken analytically from the profile polynomials.

Converting to current. A parallel current K(ψ)B (plus the Pfirsch-Schlüter part, which carries no net toroidal current) gives dI/dψN = K F ⟨1/R²⟩ (dV/dψN) / 2π with K = ⟨j·B⟩/⟨B²⟩. I integrated this over ψN to get I_bs and f_bs = I_bs / Ip. I plot j_∥ as ⟨j·B⟩/B0 and compare with the equilibrium's ⟨j·B⟩ = F p' + F' ⟨B²⟩/μ0.

Self-consistent equilibrium (version 2). The Module 2 current model is J_φ = a_p R fp(ψN) + c_F fF(ψN)/R. I added a third, bootstrap term FF'_bs/(μ0 R), with FF'_bs = μ0 F ⟨j_bs·B⟩/⟨B²⟩, which is the toroidal part of a parallel current K B. The pressure term is unchanged (a_p still set by βp), and c_F is still set by Ip = 15 MA, so the driven/ohmic current keeps the original (1 − ψN²) shape and shrinks by however much current the bootstrap term supplies. F² is rebuilt from the full FF'. Each outer step runs the Module 2 Picard loop to 1e-10 with the bootstrap term frozen (warm start), recomputes j_bs on the new surfaces, and updates FF'_bs with under-relaxation 0.7. I ran it at βp = 0.65 and 1.3. The new code is selfconsistent.py and run_sc.py; it reuses the Module 2 operator, axis finder, spline extension and diagnostics.

Sensitivity runs: two other density shapes, and Sauter's finite-collisionality coefficients (ν*_e, ν*_i from the same paper). βp scan: I re-solved the equilibrium at βp = 0.3, 0.65, 1.0 and 1.3 with Ip, B0, shape and profile shapes fixed. The whole run takes 81 s.

## Validation (observed numbers)

- Trapped fraction, analytic circular model (B ∝ 1/(1 + ε cos θ)): f_t / (1.46 √ε) = 1.0016, 1.0015 and 0.9997 at ε = 10⁻⁴, 10⁻³ and 10⁻². It falls to 0.973 at ε = 0.1 and 0.904 at ε = 0.3. The exact value stays within 0.25% to 1.4% of the Lin-Liu and Miller (1995) circular fit over ε = 10⁻⁴ to 0.5. Doubling the λ and θ resolution changes f_t by less than 2 × 10⁻¹⁴.
- Trapped fraction through the full GS pipeline: a circular equilibrium with R0/a = 50 gives f_t within 0.04% to 0.25% of the analytic model at each surface's own ε (ε from 0.004 to 0.019). The gap grows with ε, as expected since a real surface's B is not exactly 1/(1 + ε cos θ). f_t / (1.46 √ε) is 0.995 to 1.0005 there.
- q against Module 2: q0 = 0.8755 (axis Hessian) and 0.8755 (extrapolated from the profile), q95 = 2.7258, q_edge = 3.3585. Module 2 reported 0.88, 2.73 and 3.36.
- q from a direct 3-D field-line integration (following B around the torus three poloidal turns): matches the ray integral to 3 × 10⁻⁹ at ψN = 0.1 (q = 0.92861), 2.6 × 10⁻⁹ at 0.5 (q = 1.26717) and 9.5 × 10⁻⁸ at 0.95 (q = 2.72584). The field line drifts by at most 6 × 10⁻⁸ in ψN over three turns.
- Volume from the surface integrals: 798.759 m³, against 798.762 m³ from the grid (−3.3 × 10⁻⁶).
- Toroidal current from ⟨J_φ/R⟩ dV/2π: 15.0002 MA (error 1.1 × 10⁻⁵).
- Applying the K B formula to the equilibrium's own ⟨j·B⟩ gives 14.698 MA. The expected gap is the net toroidal part of the diamagnetic current, ∫ p' ⟨Bp²⟩/⟨B²⟩ dV/2π = 0.3023 MA, which matches the observed 0.3023 MA.
- Convergence of f_bs: 0.21342 (257 grid, 240 surfaces), 0.21341 (480 surfaces), 0.21340 (129 grid).
- Self-consistent loop: Ip stays at 15 MA to 2e-11 and Ampère's law to 3.5e-5. Two convergence measures: the change in computed f_bs between outer steps drops below 1e-3 after 1 step (βp = 0.65) and 2 steps (βp = 1.3), but that is misleading, because f_bs depends mostly on the pressure profile, which barely moves. The stricter measure is the gap between the f_bs computed on an equilibrium and the f_bs that equilibrium actually carries. It falls by about a factor of 3.4 per step and drops below 1e-3 after 5 steps at both βp. I ran to 7 and 8 steps, ending with gaps of 4.4e-5 and 2.0e-5. Each run takes about 30 s.

## Results (observed numbers)

Base case (βp = 0.65, ν* = 0, base density):

| Quantity | Value |
|---|---|
| I_bs | 3.20 MA |
| f_bs = I_bs / Ip | 0.213 |
| f_bs with finite-ν* Sauter coefficients | 0.212 |
| Peak j_bs,∥ | 0.275 MA/m² at ψN = 0.27 (ρ = 0.52) |
| Equilibrium j_∥ on axis | about 1.56 MA/m² |
| j_bs / j_∥ at ψN = 0.1, 0.5, 0.9 | 0.16, 0.25, 0.25 |
| Share of I_bs outside ψN = 0.5 | 42% |
| L31 (∂ln p), L32 (∂ln T_e), L34 α (∂ln T_i) pieces | +6.10, −1.03, −1.87 MA |
| f_t / (1.46 √ε) across the plasma | 0.81 (edge) to 0.997 (near axis) |
| f_t at ψN = 0.5 and 0.95 | 0.590 (1.46 √ε: 0.662) and 0.672 (0.813) |
| T0 at n0 = 10²⁰ m⁻³ | 36.3 keV |
| ν*_e at ψN = 0.5, 0.75, 0.9 | 0.010, 0.10, 3.0 |

Density split (ν* = 0): flat n gives f_bs = 0.202; base gives 0.213; n ∝ √p (half the gradient in density) gives 0.304. With finite ν* the same three are 0.202, 0.212 and 0.299.

If I_bs is instead defined as ∫ ⟨j_bs·B⟩/B0 dA over the poloidal cross-section, it is 3.38 MA (f_bs = 0.225), 5.6% higher than the K B definition.

βp scan (ν* = 0, ε = a/R0 = 0.323):

| βp | βN | q0 | q95 | f_bs | f_bs, finite ν* | C_eff = f_bs / (√ε βp) |
|---|---|---|---|---|---|---|
| 0.30 | 0.89 | 1.10 | 2.68 | 0.108 | 0.107 | 0.63 |
| 0.65 | 1.94 | 0.88 | 2.73 | 0.213 | 0.212 | 0.58 |
| 1.00 | 2.98 | 0.71 | 2.77 | 0.302 | 0.301 | 0.53 |
| 1.30 | 3.88 | 0.61 | 2.81 | 0.368 | 0.366 | 0.50 |

Linear fit: f_bs = 0.260 βp + 0.037. Power-law fit: f_bs ∝ βp^0.84. Best single C through the origin: 0.52. The estimate f_bs ≈ C √ε βp with C = 0.6 to 0.7 gives 0.22 to 0.26 at βp = 0.65 and 0.44 to 0.52 at βp = 1.3.

Self-consistent equilibria (Ip = 15 MA, same pressure):

| Quantity | βp = 0.65, Module 2 | βp = 0.65, self-consistent | βp = 1.3, Module 2 | βp = 1.3, self-consistent |
|---|---|---|---|---|
| f_bs | 0.2134 | 0.2144 | 0.3677 | 0.3690 |
| Driven / ohmic current | 15 MA (none labeled bootstrap) | 11.78 MA | 15 MA | 9.46 MA |
| q0 (axis) | 0.876 | 1.024 | 0.606 | 0.758 |
| q minimum | 0.876 (on axis) | 0.993 at ψN = 0.06 | 0.606 (on axis) | 0.727 at ψN = 0.06 |
| q at ψN = 0.1, 0.5 | 0.929, 1.267 | 0.998, 1.282 | 0.662, 1.032 | 0.734, 1.048 |
| q95 | 2.726 | 2.732 | 2.805 | 2.817 |
| li(3) | 0.834 | 0.827 | 0.972 | 0.966 |
| Magnetic axis R | 6.4263 m | 6.4247 m | 6.5529 m | 6.5495 m |

Comparison with published scalings at the same equilibria (both described under Interpretation): the ITER 1989 guideline scaling gives 0.173 (Module 2) and 0.185 (self-consistent) at βp = 0.65, and 0.348 and 0.389 at βp = 1.3. C√ε βp with C = 1/3 gives 0.12 and 0.25; with C = 0.45 it gives 0.17 and 0.33.

## Interpretation

At ITER-like βp = 0.65 this model says about a fifth of the current (3.2 of 15 MA) would be self-driven. My profiles were not fit to any published ITER scenario, so I would not compare this number to ITER's design value without that step.

The bootstrap current peaks at mid-radius, not at the edge or the axis. Near the axis the trapped fraction is small (f_t ∝ √ε); near the edge my pressure profile goes to zero with zero slope, so there is no gradient to drive it. A real H-mode pedestal would add a sharp edge peak that this model cannot show.

The ∂ln p term drives the current, and the two temperature terms take back about 47% of it. That is why the split between density and temperature gradients matters: moving half the gradient into density raises f_bs from 0.21 to 0.30, a bigger effect than collisionality (under 1%), the grid, or the trapped-fraction formula.

1.46 √ε is a large-aspect-ratio result. It is accurate below ε ≈ 0.03 but overestimates f_t by up to 23% at the ITER edge (ε ≈ 0.32). Using it in place of the exact formula would inflate f_bs.

f_bs grows a little slower than linearly with βp (exponent 0.84). At fixed Ip and fixed profile shapes, raising βp pushes q0 down (1.10 to 0.61) and shifts the axis outward, and C_eff drops from 0.63 to 0.50.

On the rule of thumb f_bs ≈ C √ε βp: I could not find a source for C = 0.6 to 0.7, so I no longer use that range. The sources I did find give smaller values. Wesson, Tokamaks (3rd ed., 2004, Sec. 4.9) writes the total bootstrap current as roughly c ε^(1/2) βp times Ip with "c typically around 1/3" (I read this from a scanned copy of the book, so it is worth checking against print). Joffrin and JET contributors (EPS 2007, EFDA-JET preprint EFDC070346) give C ≈ 0.45, depending weakly on profiles. My Sauter calculation gives C_eff = 0.50 to 0.63, above both. The ITER 1989 Physics Design Guidelines scaling, f_bs = C_BS (√ε βp)^1.3 with C_BS depending on q95/q0 (as documented in the UKAEA PROCESS systems code), lands closer: 0.17 vs my 0.21 at βp = 0.65 and 0.35 vs 0.37 at βp = 1.3. The spread between sources is itself the main lesson: C depends on profile shapes and on how βp and ε are defined, so any single C is an order-of-magnitude rule.

Feeding the bootstrap current back into the equilibrium barely changes the amount of bootstrap current (f_bs up by 0.001) or the edge (q95 up by 0.006 to 0.012). It does change the core. Because the bootstrap current is off-axis and the driven part shrinks everywhere in proportion, the total current is no longer peaked on axis: it now peaks near ρ ≈ 0.25. That lifts q0 by about 0.15 at both βp and gives a slightly hollow q profile with its minimum off axis. At βp = 0.65 this moves q0 from 0.88 to 1.02, which matters for sawteeth, since the q = 1 surface nearly disappears (q_min = 0.993). That result depends on my choice to scale the driven current with a fixed shape; a real ohmic current would follow the temperature profile and would partly fill the core back in. li(3) drops by less than 0.01 because most of the current is still in the driven part.

## Limitations

- Pressure profile shape is fixed by Module 2's p' ∝ (1 − ψN): no pedestal, and the edge gradient vanishes. Edge bootstrap current is therefore essentially absent.
- The density shape is chosen, not measured. f_bs ranges from 0.20 to 0.30 across the three shapes I tried.
- T0 = 36 keV at n0 = 10²⁰ m⁻³ is hotter than ITER's planned core (around 20 to 25 keV). It matters only for the collisionality sensitivity, not the ν* = 0 result.
- The self-consistent version (v2) keeps the driven current's shape fixed and only scales it. A real ohmic current follows the conductivity (about T^(3/2)) and relaxes over the resistive time, so the core q change shown here is a fixed-shape estimate, not a transport prediction.
- Sauter coefficients transcribed by hand from the 1999 paper and 2002 erratum. The ν* = 0 limit is well tested above; the finite-ν* coefficients are not independently cross-checked against another code.
- T_e = T_i, Z_eff = 1, no impurities, no fast-particle or rotation effects.
- No source found for C = 0.6 to 0.7. The values I quote (Wesson's 1/3, Joffrin's 0.45) came from web copies: a scanned (OCR) Wesson text and the EFDA-JET preprint. The 1989 ITER scaling is quoted as documented by the PROCESS code, not from the original (non-public) 1989 guidelines.
- Fixed boundary with no X-point, as in Module 2.

## Next steps

- Replace the fixed-shape driven current with a neoclassical-conductivity ohmic profile (j_ohm ∝ σ_neo(T) E) so the core q change is physical.
- Add an H-mode pedestal to p(ψ) and see how much edge bootstrap current it carries.
- Cross-check the Sauter coefficients against an open code (for example the bootstrap routines in OMFIT or a published benchmark table).
- Repeat for the δ = −0.33 equilibrium from Module 2 to see whether negative triangularity changes f_bs at fixed βp.
