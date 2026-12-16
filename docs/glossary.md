# Glossary for the fusion portfolio

Plain-language definitions of 69 terms that come up across the modules and at PPPL. Formulas use SI units unless the line says otherwise; T means temperature in energy units (eV or keV) when it appears next to a density n.

Module tags: **M1** Build Your Own Tokamak (TokaMaker free-boundary equilibria), **M2** fixed-boundary Grad-Shafranov solver and shaping, **M3** guiding-centre and full orbits, **M4** 1D electrostatic PIC, **M6** 2D electrostatic PIC with a magnetic field, **LD** the D-T Lawson diagram, **PPPL** a term you will hear around the lab even if no module computes it.

Terms are grouped by topic, roughly in the order you meet them. Numbers marked "about" are order-of-magnitude values for conversation, not design values.

---

## A. Tokamak geometry and equilibrium

**1. Tokamak.** A doughnut-shaped (toroidal) magnetic bottle where a strong toroidal field from external coils plus a weaker poloidal field from current flowing in the plasma make field lines that spiral around the torus. The name is a Russian acronym for "toroidal chamber with magnetic coils". *(M1, M2, M3, LD)*

**2. Toroidal and poloidal directions; axisymmetry.** Toroidal (angle φ) is the long way around the doughnut and poloidal (angle θ) is the short way around its cross-section; in a tokamak the poloidal field B_p is usually about ten times weaker than the toroidal field B_φ. An ideal tokamak looks the same at every toroidal angle (axisymmetry), so the equilibrium can be solved in one R-Z cross-section and toroidal canonical momentum is conserved in M3. *(M1, M2, M3)*

**3. Major radius, minor radius, aspect ratio.** R₀ is the distance from the machine's central axis to the centre of the plasma, a is the plasma's half-width, and A = R₀/a is the aspect ratio. The inverse aspect ratio ε = a/R₀ (or r/R₀ for an inner surface) appears in almost every tokamak formula. *(M1, M2, M3)*

**4. Poloidal flux ψ.** The poloidal magnetic flux through a horizontal disk bounded by the circle at (R, Z), often divided by 2π ("flux per radian"). Contours of ψ in the R-Z plane are the flux surfaces, and B_p = ∇ψ × ∇φ up to sign and 2π conventions, which differ between codes. *(M1, M2, M3)*

**5. Flux surface and magnetic axis.** A flux surface is a nested, doughnut-shaped surface that field lines lie on and never leave. Heat and particles stream along field lines so fast that pressure is nearly constant on each surface, so p = p(ψ). The innermost surface shrinks to a single circle, the magnetic axis, where ψ has its extremum. *(M1, M2, M3)*

**6. Grad-Shafranov equation.** The force-balance equation J × B = ∇p written for an axisymmetric plasma: Δ*ψ = −μ₀R² dp/dψ − F dF/dψ, where Δ*ψ = R ∂/∂R(1/R ∂ψ/∂R) + ∂²ψ/∂Z² and F = R B_φ. You choose the two free profiles p(ψ) and F(ψ) and solve for ψ. *(M1, M2)*

**7. Solov'ev equilibrium.** The special case where dp/dψ and F dF/dψ are constants, which makes the Grad-Shafranov equation solvable with polynomials. Cerfon and Freidberg (2010) extended it to fit realistic shapes, which is why it is the standard first test for a new solver. *(M2)*

**8. Fixed-boundary vs free-boundary equilibrium.** Fixed-boundary means you prescribe the plasma's outer shape and solve inside it (M2). Free-boundary means you prescribe coil currents and let the plasma find its own shape, including X-points, which is what TokaMaker does in M1 and what machine design needs. *(M1, M2)*

**9. Safety factor q and magnetic shear.** q is the number of times a field line goes around the torus the long way for each trip around the short way; for a large-aspect-ratio circular plasma q ≈ r B_φ / (R₀ B_p). Magnetic shear s = (r/q) dq/dr measures how fast q changes between surfaces, and helps stop perturbations from lining up with the field on neighbouring surfaces. *(M1, M2, M3)*

**10. q95.** The safety factor on the flux surface that encloses 95% of the poloidal flux between the axis and the separatrix. It replaces the edge q because q goes to infinity exactly on an X-point separatrix; typical operation is q95 ≈ 3 to 5, and q95 below about 2 is very disruption-prone. At fixed size and field, q95 ∝ 1/I_p and rises with elongation. *(M1, M2)*

**11. Shafranov shift.** The outward shift of the inner flux surfaces relative to the boundary, caused by plasma pressure and the hoop force of the toroidal current. A rough large-aspect-ratio estimate at the axis is Δ ≈ (a²/2R₀)(β_p + l_i/2), so it grows when you raise the pressure in M2. *(M1, M2)*

**12. Elongation κ and vertical instability.** Elongation κ = b/a is the cross-section's half-height over its half-width. It lets a machine carry more current at the same q95 and field, which improves confinement and beta limits. The cost is vertical instability: an elongated plasma drifts up or down unless a feedback system and a nearby conducting wall hold it, and for a conventional aspect ratio κ much above about 1.8 to 2 becomes very hard to control. *(M1, M2)*

**13. Triangularity δ (positive and negative).** How much the cross-section looks like a "D": δ = (R_geo − R_top)/a, where R_top is the radius of the highest point (upper and lower values are often averaged). Positive δ (the usual "D") raises stability limits. Negative triangularity (the point of the D facing outward) gave H-mode-like confinement without ELMs on TCV and DIII-D; whether that carries to a power plant is still an open research question. *(M1, M2, PPPL)*

**14. X-point, separatrix and last closed flux surface (LCFS).** An X-point is where the poloidal field vanishes and ψ contours cross. The separatrix is the flux surface through it, dividing closed field lines (confined plasma) from open ones that hit material. Without an X-point, a solid limiter touching the edge sets the LCFS instead. *(M1, M2)*

**15. Divertor and scrape-off layer.** The divertor is the region beyond the X-point where open field lines are led onto armoured target plates, so heat and helium ash land away from the main plasma. The thin layer of open field lines just outside the separatrix is the scrape-off layer (SOL). *(M1, PPPL)*

**16. Plasma current, PF coils and central solenoid.** The plasma current I_p (mega-amperes) flows toroidally and makes the poloidal field. The central solenoid in the hole of the doughnut drives it like a transformer primary, and the poloidal field (PF) coils around the outside position and shape the plasma; in TokaMaker you set or optimize these coil currents to hit a target shape. *(M1)*

---

## B. Pressure, current and operating limits

**17. Beta β.** Plasma pressure divided by magnetic pressure, β = 2μ₀p / B². Tokamaks typically run at a few percent. Fusion power density at fixed β scales roughly as β²B⁴, which is why stronger magnets matter so much. *(M1, M2, LD)*

**18. Poloidal beta β_p.** Pressure compared with the poloidal field only: β_p = 2μ₀⟨p⟩ / B_pa², where B_pa = μ₀I_p / L_p is the average poloidal field on a boundary of length L_p. It is a TokaMaker target in M1 and drives the Shafranov shift. *(M1, M2)*

**19. Normalized beta β_N and the Troyon limit.** β_N = β(%) · a(m) · B_T(T) / I_p(MA) removes the trivial dependence on current so machines can be compared. Troyon and others found that β_N above roughly 2.8 to 3.5 triggers pressure-driven kink and ballooning instabilities, unless a conducting wall or active control helps. *(M2, PPPL)*

**20. Greenwald limit.** An empirical density limit: n_G (10²⁰ m⁻³) = I_p(MA) / (π a²(m)). Above it tokamaks tend to disrupt; the physics behind it is still being researched. *(LD, PPPL)*

**21. Internal inductance l_i.** A dimensionless measure of how peaked the current profile is, roughly l_i = ⟨B_p²⟩ / B_pa² (volume average over the edge value). Peaked current gives high l_i and broad current gives low l_i; several normalizations (l_i(1), l_i(3)) exist, so check which one a code reports. *(M1, M2)*

**22. Kink instability and the Kruskal-Shafranov limit.** A current-carrying plasma column can buckle into a helix like a twisted garden hose. Ideal MHD says the external kink is avoided if the edge q stays above 1; in practice tokamaks keep q95 above about 2. *(M1, M2)*

**23. Bootstrap current.** A toroidal current the plasma drives by itself from its own pressure gradient: trapped particles on banana orbits carry a net current where the density gradient is, and collisions hand that momentum to passing particles. A rough estimate is j_bs ≈ −(√ε / B_p) dp/dr; reactors want a large bootstrap fraction so they need less external current drive. *(M3, PPPL)*

**24. Energy confinement time τ_E.** Stored plasma energy divided by the power lost, τ_E = W / P_loss: how good the "insulation" is. In real tokamaks it is predicted from empirical scaling laws such as IPB98(y,2). *(LD)*

**25. L-mode, H-mode and ELMs.** L-mode (low confinement) is the default. H-mode, found on ASDEX in 1982, forms an edge transport barrier (the "pedestal") once heating passes a threshold and roughly doubles τ_E; ITER's design assumes it. Edge-localized modes (ELMs) are repeated bursts that crash the pedestal and dump energy on the divertor in under a millisecond, so ITER-scale ELMs must be suppressed or avoided. *(LD, PPPL)*

**26. Disruption and runaway electrons.** A disruption is a sudden loss of confinement: the heat goes in about a millisecond (thermal quench), then the current decays (current quench), putting large forces on the vessel. The collapsing current induces a strong electric field, and since collisional drag on fast electrons falls as they speed up, some "run away" to tens of MeV and can damage the wall. *(M1, M3, PPPL)*

---

## C. Single-particle motion and orbits

**27. Cyclotron frequency and gyroradius.** A charged particle circles a field line at Ω = |q|B/m with radius ρ = m v⊥ / (|q|B). For electrons f_ce ≈ 28 GHz per tesla; in a reactor-grade tokamak ρ is a few millimetres for ions and tens of microns for electrons, far smaller than the machine. *(M3, M6)*

**28. Guiding centre.** The centre of the gyration circle. When ρ is small compared with the distance over which B changes, you can follow just the guiding centre (fast parallel motion plus slow drifts) instead of the full spiral, saving huge amounts of computing time; M3 compares the two. *(M3)*

**29. Drifts (E×B, grad-B, curvature).** Slow guiding-centre motions across field lines: v_E = E × B / B², the same for all charges, plus grad-B and curvature drifts that go in opposite directions for ions and electrons and push them vertically in a tokamak. That vertical charge separation is why a tokamak needs twisted field lines (a poloidal field). *(M3)*

**30. Magnetic moment μ (an adiabatic invariant).** μ = m v⊥² / (2B). An adiabatic invariant is a quantity that stays nearly constant when conditions change slowly compared with a periodic motion; μ is conserved as long as B changes little over one gyro-orbit, so a particle moving into stronger field gains v⊥ and loses v∥. *(M3)*

**31. Magnetic mirror force.** The force F∥ = −μ ∂B/∂s along a field line that pushes particles out of strong-field regions. Since B ∝ 1/R in a tokamak, the inboard side acts as a magnetic mirror. *(M3)*

**32. Toroidal canonical momentum P_φ.** P_φ = m R v_φ + qψ (the sign of the ψ term depends on how ψ is defined). It is exactly conserved in an axisymmetric field, which limits how far a particle can drift from its flux surface. *(M3)*

**33. Passing and trapped particles; banana orbit.** A passing particle has enough parallel velocity to go all the way around poloidally. A trapped particle is reflected by the mirror force before reaching the inboard side and bounces on the outboard side; its drift-shifted path in the R-Z plane looks like a banana, with width about Δ_b ≈ qρ / √ε, much wider than a gyroradius. *(M3)*

**34. Trapped fraction.** The share of particles that are trapped. A simple velocity-space estimate gives f_t ≈ √(2ε) at the outboard midplane; the flux-surface-averaged value used in neoclassical theory is about f_t ≈ 1.46 √ε for small ε. *(M3)*

**35. Bounce frequency and collisionality ν\*.** A deeply trapped particle completes its banana at about ω_b ≈ (v_th / qR) √(ε/2). Collisionality ν* compares the collision rate that knocks particles out of trapping with ω_b; ν* < 1 is the "banana regime" where bananas complete, which is where reactor cores sit. *(M3, PPPL)*

**36. Neoclassical transport.** Collisional transport of heat and particles worked out with the real toroidal orbits (bananas) instead of simple gyro-orbits. It is larger than classical transport but, for most species, much smaller than the turbulent transport measured in experiments. *(M3, PPPL)*

**37. Gyrokinetics.** A reduced kinetic theory that averages over the fast gyration but keeps finite-gyroradius effects, used to simulate plasma turbulence. PPPL's XGC and GTC are gyrokinetic PIC codes, the big cousins of M4 and M6. *(PPPL)*

---

## D. Plasma waves and kinetic theory

**38. Debye length λ_D.** The distance over which a plasma screens out the field of a charge: λ_D = √(ε₀T_e / (n e²)) ≈ 7430 √(T_e[eV] / n[m⁻³]) m. Distances much bigger than λ_D look neutral, and PIC grids must resolve it. *(M4, M6)*

**39. Plasma frequency ω_pe.** The natural oscillation rate of electrons pulled back by the ions' charge: ω_pe = √(n e² / (ε₀ m_e)) ≈ 56.4 √n[m⁻³] rad/s. It sets the time step in M4 and M6. *(M4, M6)*

**40. Plasma parameter and quasineutrality.** The plasma parameter N_D = (4π/3) n λ_D³ is the number of particles in a Debye sphere; when it is large, collective behaviour beats two-body collisions, which is what PIC imitates with far fewer macroparticles. Quasineutrality means electron and ion densities are almost equal on scales larger than λ_D. *(M4, M6)*

**41. Langmuir wave and Bohm-Gross relation.** The electron plasma wave. Its fluid dispersion relation is ω² = ω_pe² + 3k²v_th² with v_th² = T_e/m_e, valid when kλ_D is small. *(M4)*

**42. Vlasov equation.** The collisionless kinetic equation ∂f/∂t + v·∇f + (q/m)(E + v×B)·∂f/∂v = 0 for the distribution function f(x, v, t). PIC is a particle-based way of solving it. *(M4, M6)*

**43. Kinetic dispersion relation and plasma dispersion function.** Linearizing the Vlasov equation for a Maxwellian (ions fixed) gives 1 + (1/(kλ_D)²)[1 + ζ Z(ζ)] = 0 with ζ = ω/(√2 k v_th), where Z is the Fried-Conte plasma dispersion function. Solving it for complex ω gives the exact Landau damping rate that M4 checks the simulation against. *(M4)*

**44. Landau damping (and inverse Landau damping).** A wave in a collisionless plasma trades energy with electrons moving at nearly its phase speed. In a Maxwellian, slightly slower electrons outnumber slightly faster ones, so on balance particles gain energy and the wave decays; for kλ_D = 0.5 the exact answer is ω ≈ (1.4156 − 0.1533 i) ω_pe. If f(v) rises with v at the phase speed (a "bump on the tail"), the same mechanism runs backwards and the wave grows. *(M4)*

**45. Two-stream instability.** Two interpenetrating electron beams are unstable: small density bunches pull in more electrons and grow exponentially, turning beam kinetic energy into field energy. For two equal cold beams the fastest growth rate is γ_max = ω_pb/2, where ω_pb is one beam's plasma frequency; it saturates by trapping electrons in phase-space vortices (electron holes). *(M4, M6)*

**46. Warm beams.** Beams with a thermal velocity spread. Spread lowers the growth rate and can switch the instability off when the thermal speed approaches the beam speed, because the two humps of f(v) merge. *(M4)*

**47. Upper hybrid frequency.** The frequency of electron oscillations across a magnetic field, where both the electric restoring force and the magnetic force act: ω_UH² = ω_pe² + ω_ce² (cold plasma). M6 checks for this peak in the field spectrum. *(M6)*

**48. Oblique beam instability.** A beam-plasma instability whose growing waves point at an angle to the beam rather than along it. In 2D runs it shows up as tilted wave fronts; with a magnetic field, electrons respond differently along and across B, which changes the growth rates and the fastest-growing angle. *(M6)*

---

## E. Particle-in-cell simulation

**49. PIC (particle-in-cell) and macroparticles.** A simulation that moves many charged macroparticles (each standing for many real particles) through fields stored on a grid. Each step: deposit charge on the grid, solve ∇²φ = −ρ/ε₀ for the field (on a periodic grid, usually with an FFT), interpolate the field back to the particles, and push them. Noise falls roughly as 1/√N per cell. *(M4, M6)*

**50. NGP and CIC weighting.** Rules for sharing a particle's charge with the grid. Nearest-grid-point puts all of it on the closest node; cloud-in-cell (linear weighting) splits it between neighbouring nodes in proportion to distance, giving smoother fields and less noise. *(M4, M6)*

**51. Leapfrog integration.** Positions and velocities are offset by half a time step, making the scheme second-order accurate and time-reversible. It is stable only if ω_pe Δt < 2, and people use ω_pe Δt ≈ 0.1 to 0.2 for accuracy. *(M4, M6)*

**52. Boris pusher.** The standard particle mover in a magnetic field: half an electric kick, a pure rotation for the magnetic part, then the other half kick. The rotation keeps the speed exactly constant in a pure magnetic field, so particles do not spiral outward over long runs. *(M3, M6)*

**53. Finite-grid instability and energy checks.** If cells are much larger than the Debye length, aliasing makes the simulated plasma heat itself up for no physical reason. Keeping Δx at or below about λ_D avoids it (the exact threshold depends on the weighting), and tracking total energy (kinetic plus field) is the quickest sign that Δt, Δx or the weighting is wrong. *(M4, M6)*

**54. Quiet start.** Loading particles in an ordered way (for example evenly spaced positions, with velocities from inverting the cumulative distribution) instead of at random, so initial noise is far below the random-loading level. It lets small linear signals like Landau damping show clearly, though the ordering can break up or cause artificial recurrences over long runs. *(M4)*

---

## F. Fusion reactions and power balance

**55. D-T reaction.** D + T → ⁴He (3.5 MeV) + n (14.1 MeV), 17.6 MeV in total. It has by far the largest reaction rate at reachable temperatures, which is why first-generation reactors use it. *(LD, M1)*

**56. Reactivity ⟨σv⟩.** The cross section times relative speed, averaged over a Maxwellian; the reaction rate per volume is n_D n_T ⟨σv⟩. For D-T it is about 1.14 × 10⁻²² m³/s at 10 keV, about 4.3 × 10⁻²² m³/s at 20 keV, and levels off near 8.5 to 9 × 10⁻²² m³/s between roughly 50 and 100 keV, peaking around 65 keV. *(LD)*

**57. Bosch-Hale fit.** The 1992 parametrization of fusion cross sections and Maxwellian reactivities for D-T, D-D and D-³He. The reactivity coefficients are in the paper's Table VII; for D-T the fit is valid from 0.2 to 100 keV and stays within about 0.25% of the underlying R-matrix data. It is the standard formula behind most Lawson plots, including LD. *(LD)*

**58. 0D power balance.** Treating the plasma as one uniform blob: dW/dt = P_α + P_ext − P_brem − W/τ_E, with W = 3nTV for equal electron and ion temperatures. LD solves this balance to draw curves of constant Q. *(LD)*

**59. Alpha heating.** The 3.5 MeV helium nuclei are charged, so they stay confined and heat the plasma: P_α = (1/4) n² ⟨σv⟩ E_α per volume for a 50-50 D-T mix. The 14.1 MeV neutrons escape and carry 80% of the energy to the blanket. *(LD)*

**60. Bremsstrahlung.** X-rays emitted when electrons are deflected by ions, about 5.35 × 10⁻³⁷ Z_eff n_e² √T_e W m⁻³ (n in m⁻³, T in keV). It escapes the plasma and sets the lowest temperature at which D-T ignition is possible, about 4 to 5 keV with Z_eff = 1. *(LD)*

**61. Lawson criterion.** The condition that fusion heating beats losses. For ignition in the 0D model: n τ_E ≥ 12T / (E_α⟨σv⟩ − 4C_B√T), where C_B is the bremsstrahlung coefficient. *(LD)*

**62. Triple product.** n T τ_E. For an ideal uniform D-T plasma the ignition requirement is lowest near 14 keV, where Wurzel and Hsu (2022, Table 3) give n T τ_E ≈ 2.9 × 10²¹ keV s m⁻³. On its own the triple product does not fix Q unless the temperature is also stated, which is why the Lawson diagram plots n τ_E against T. *(LD)*

**63. Q (fusion gain) and ignition.** Q is fusion power divided by the external heating power absorbed by the plasma; Q = 1 is "breakeven" and ITER aims for Q = 10. The best magnetic-confinement value so far is about 0.64 (JET, 1997), as compiled by Wurzel and Hsu (2022). Ignition is the limit where alpha heating alone balances all losses, so external heating can be switched off and Q → ∞. *(LD)*

**64. Q_sci vs Q_eng.** Q_sci is fusion power over the heating power delivered to the plasma (or laser energy on the target). Q_eng is the electricity a plant sends to the grid over the electricity it recirculates to run itself; Wurzel and Hsu write Q_eng = η_elec η_E (Q_sci + 1) − 1, where η_elec is the thermal-to-electric efficiency and η_E the efficiency of turning electricity into plasma heating. With typical efficiencies they estimate Q_sci of about 20 or more is needed for a practical magnetic-fusion plant. *(LD)*

---

## G. Reactor technology and the wider field

**65. Tritium breeding and TBR.** Tritium barely exists in nature, so a reactor must make its own by letting fusion neutrons hit lithium in a blanket: n + ⁶Li → T + ⁴He + 4.8 MeV. The tritium breeding ratio (tritium made per tritium burned) must be a bit above 1, typically 1.05 to 1.15 in designs. *(LD, PPPL)*

**66. HTS magnets.** High-temperature superconductors, usually REBCO tape, that carry large currents in much higher fields than older low-temperature magnets. Since fusion power density at fixed β rises as B⁴, they allow much smaller tokamaks such as Commonwealth Fusion Systems' SPARC. *(LD, M1)*

**67. Stellarator.** A torus where the field-line twist comes from complex 3D coils instead of plasma current, so it can run steady state without current-driven disruptions. Lyman Spitzer invented it at Princeton in 1951, the start of what became PPPL; Wendelstein 7-X in Germany is the largest today. *(PPPL)*

**68. Spherical tokamak.** A tokamak with a very low aspect ratio (A below about 2), shaped more like a cored apple. It reaches high β at modest field; PPPL's NSTX-U and the UK's MAST-U are the main examples. *(M1, M2, PPPL)*

**69. ITER.** The international tokamak being built in France, designed for Q = 10 with about 500 MW of fusion power. Its geometry is the reference case in M1. *(M1, LD)*
