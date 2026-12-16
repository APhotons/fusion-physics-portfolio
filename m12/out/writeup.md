# Module 12: Predicting fusion gain for my own design

Manav S. Thompson, fusion portfolio, December 2026

## Question

My TokaMaker design v32 was built to SPARC's targets (B0 12.2 T, Ip 8.7 MA, R_geo 1.80 m, a 0.60 m, kappa 1.88, delta 0.51, plasma volume 20.3 m^3). An equilibrium says nothing about how much fusion power the plasma makes. Here I ask: if the plasma confines energy as well as the ITER H-mode scaling predicts, what fusion gain Q = P_fus / P_aux does v32 reach with SPARC's ICRF heating, and how does that compare with the published SPARC design?

## Method

**Geometry from my own equilibrium.** The radial coordinate is rho = sqrt(V/V_total). From the saved TokaMaker flux map (Module 10 export) I computed V(rho), the cross-section area and the transport metric G = dV/drho times the surface average of |grad rho|^2, using the co-area formula on the (R, Z) grid. The volume comes out 20.34 m^3 (TokaMaker reported 20.33) and the areal elongation S/(pi a^2) is 1.646.

**Equations.** Steady-state electron and ion heat diffusion, d/drho(G n chi dT/drho) = -V' S, solved by a node-centred finite-volume scheme with electron-ion exchange treated implicitly and the other sources updated by damped Picard iteration until temperatures change by less than 1e-10. T = 0.2 keV at rho = 1.

Source terms and the published formulas behind them:
- D-T reactivity: Bosch and Hale (1992), Nucl. Fusion 32, 611. Each fusion gives 17.6 MeV, 3.52 MeV of it to the alpha, deposited locally.
- Alpha energy split between ions and electrons: Stix (1972), Plasma Phys. 14, 367 (critical energy E_c = 14.8 A_alpha Te [sum n_j Z_j^2/(n_e A_j)]^(2/3)).
- Bremsstrahlung: NRL Plasma Formulary (Huba 2019), 5.34e-37 Zeff ne^2 sqrt(Te[keV]) W/m^3, the same coefficient as the portfolio Lawson calculator. Total radiation is taken as 2.25 times bremsstrahlung, following Creely et al. (2020), who report that their impurity radiation model was roughly equivalent to that factor for SPARC.
- Electron-ion exchange: Wesson, Tokamaks (2011), tau_e = 1.09e16 Te^1.5/(n_e lnLambda), lnLambda = 17.
- Ohmic heating: Spitzer resistivity as in Wesson (2011), 1.65e-9 Zeff lnLambda / Te^1.5 Ohm m, with a uniform loop voltage set to carry 8.7 MA.
- ICRF: a Gaussian on axis (width 0.25 in rho), half to electrons, half to ions (my assumption).

**Confinement.** chi_e = chi_i = chi_0 (1 + 3 rho^2), cut to 15% of that value outside rho = 0.93 to mimic an H-mode edge barrier. The level chi_0 is not chosen by hand: it is iterated until tau_E = W / P_loss equals H98 times the IPB98(y,2) scaling (ITER Physics Basis 1999, as written in Creely et al. 2020, eq. 4.1), with P_loss = P_alpha + P_aux + P_ohm - P_rad as defined there, M = 2.5 and line-averaged density.

**Density and composition.** Fixed shape n_e = n_0 [0.3 + 0.7 (1 - rho^2)^0.754], which gives a peaking n_0/<n> = 1.43 (Creely et al. 2020 use nu_ne = nu_ni + 0.1 = 1.43). Line-averaged density on the midplane chord is set to Greenwald fraction 0.37 (Greenwald 2002, n_G = Ip / (pi a^2)), the same fraction as SPARC. Fuel fraction n_DT/n_e = 0.85, 6% helium and Zeff = 1.5, all from Creely et al. (2020).

**Runs.** One run takes about 0.2 s. I scanned P_aux from 5 to 40 MW and H98 from 0.8 to 1.2 (60 runs). I also ran a benchmark: the same model on SPARC's published size and shape (R0 1.85 m, a 0.57 m, kappa_a 1.75, <n_e> = 3.1e20 m^-3), with my v32 geometry scaled to those values. All runs, figures and validation together take about 25 s on one core.

## Published values checked

I opened Creely et al. (2020), "Overview of the SPARC tokamak", J. Plasma Phys. 86, 865860502, through the full-text copy at research.chalmers.se/publication/519720/file/519720_Fulltext.pdf and the Cambridge Core abstract page. Its Table 2 (full-field H-mode) gives Q = 11.0, P_fusion = 140 MW, P_RF = 11.1 MW, P_ohmic = 1.7 MW, tau_E = 0.77 s, H98 = 1.0, <Te> = 7.3 keV, <n_e> = 3.1e20 m^-3, f_G = 0.37, beta_N = 1.0, Zeff = 1.5 and temperature peaking 2.5. The 25 MW figure is the maximum ICRF power the system is designed to couple ("up to 25 MW of 120 MHz ICRH"). It is not the power used at the Q = 11 point. That point uses 11.1 MW. So I report results at both 25 MW (as asked) and 11.1 MW (for a like-for-like comparison).

## Validation

1. **Analytic steady states (no physics sources).** In a cylinder with uniform heating and flat density:
   - Constant chi: the exact answer is the parabola T = T_a + S a^2 (1 - rho^2)/(4 n chi). Maximum relative error 3e-11 on every grid from 26 to 401 points. The scheme is exact for this case, so this tests the bookkeeping, not the accuracy.
   - chi = chi_0 (1 + 3 rho^2): the exact answer is T = T_a + S a^2 ln(4/(1 + 3 rho^2)) / (12 n chi_0). Maximum relative error 1.9e-4 at 26 points and 3.0e-6 at 201 points (the production grid). Measured convergence order 2.03.
2. **Global energy balance at the 25 MW operating point.** Heating in (alpha 20.84 + ICRF 25.00 + ohmic 0.75 = 46.59 MW) against losses out (conducted through the edge 38.83 + radiated 7.76 = 46.59 MW) differs by 9.0e-5 (0.009%). Q changes by 0.005% between 101 and 401 radial points.
3. **Lawson calculator consistency.** I ported the portfolio page's 0D calculator line for line. For a uniform plasma (12 keV, 2.5e20 m^-3, fuel fraction 0.85) the 1D code's alpha heating and bremsstrahlung densities equal the calculator's to 2e-16 (same Bosch-Hale fit, same constants, P_fus = 5 P_alpha). Fed with this run's volume averages (<n_e> = 2.50e20 m^-3, density-weighted <T_i> = 9.40 keV, tau_E = 0.571 s; triple product 1.34e21 keV s m^-3), the calculator gives Q = 2.11 and P_fus = 62.6 MW. The 1D model gives Q = 4.17 and P_fus = 104.2 MW. The 1.66 ratio in fusion power is the expected profile effect: fusion power goes as n^2 <sigma v>(T), and averaging a peaked profile before computing it underestimates it. The calculator's Q also books losses as 3nT/tau_E with n_i = n_e and does not count ICRF heating separately. So the two are consistent where they should agree exactly, and the gap elsewhere has a named cause.

## Observed results

Design v32, H98 = 1, f_G = 0.37:

| Quantity | P_aux = 25 MW | P_aux = 11.1 MW | SPARC published (Creely 2020) |
|---|---|---|---|
| Q = P_fus/P_aux | 4.17 | 6.01 | 11.0 (P_fus/(P_RF+P_ohm)) |
| Q including ohmic | 4.05 | 5.49 | 11.0 |
| P_fus (MW) | 104.2 | 66.8 | 140 |
| tau_E (s) | 0.571 | 0.949 | 0.77 |
| beta_N | 1.03 | 0.82 | 1.0 |
| <T_e> (keV) | 8.29 | 6.58 | 7.3 |
| T_e0 (keV) | 24.3 | 20.0 | not tabulated |
| T peaking T_0/<T> | 2.93 | 3.04 | 2.5 (assumed) |
| <n_e> (1e20 m^-3) | 2.50 | 2.50 | 3.1 |
| P_rad, P_ohm (MW) | 7.76, 0.75 | 6.91, 1.06 | 1.7 ohmic |

Q across the scan (full table in results.json): at 25 MW, Q = 2.37, 3.21, 4.17, 5.22 and 6.34 for H98 = 0.8, 0.9, 1.0, 1.1, 1.2. At 11.1 MW, Q = 2.97, 4.32, 6.01, 8.07 and 10.45. Q falls with P_aux on every H98 curve while P_fus rises (104 MW at 25 MW and H98 = 1, 131 MW at 40 MW).

H98 needed for Q = 11 (bisection): 1.22 for v32 at 11.1 MW, 1.59 for v32 at 25 MW, and 1.06 for the benchmark on SPARC's published parameters at 11.1 MW.

Benchmark on SPARC's published size, shape and density at 11.1 MW and H98 = 1: Q = 8.92, P_fus = 99.0 MW, tau_E = 1.00 s, beta_N = 0.95, <T_e> = 6.43 keV. v32 run at the same <n_e> = 3.1e20 (f_G = 0.46 on v32's larger minor radius): Q = 7.11, P_fus = 78.9 MW.

Sensitivity at 25 MW, H98 = 1 (baseline Q = 4.17, temperature peaking 2.93):

| Change | Q | P_fus (MW) | T peaking |
|---|---|---|---|
| radiation = bremsstrahlung only | 4.30 | 107.6 | 2.84 |
| no edge barrier (chi not reduced at edge) | 5.25 | 131.3 | 3.92 |
| stronger edge barrier (chi to 5%) | 3.34 | 83.4 | 2.17 |
| chi_i = 0.5 chi_e | 4.93 | 123.2 | 2.75 |
| chi_i = 2 chi_e | 3.46 | 86.5 | 3.28 |
| ICRF 30% to electrons | 4.70 | 117.6 | 2.73 |
| broad ICRF deposition (width 0.5) | 3.78 | 94.5 | 2.31 |
| T_edge = 0.5 keV | 4.09 | 102.2 | 2.86 |
| flat core chi (c = 0) | 3.40 | 85.1 | 1.97 |
| f_G = 0.5 | 5.60 | 140.1 | 3.01 |

Every one of these runs has the same stored energy at its own P_loss, so the spread (Q from 3.3 to 5.6) comes from how that energy is distributed in radius, not from how much there is.

## Interpretation

- The comparison with the published Q = 11 has to be made at matched heating. SPARC's design point uses 11.1 MW of the 25 MW available, because Q is a ratio and the extra power raises P_loss, which the scaling punishes through P_loss^-0.69. My model shows the same thing: on every H98 curve, adding heating raises fusion power but lowers Q.
- At matched heating (11.1 MW, H98 = 1) my model gives v32 a Q of 6.0, about half of the published 11. Two separate things seem to add up to that gap. First, the model itself runs low: on SPARC's own parameters it gives Q = 8.9 and 99 MW, not 11 and 140 MW. Creely's 0D method fixes the temperature peaking at 2.5 and finds <T> = 7.3 keV. My transport solution chooses its own profile and settles at <T_e> = 6.4 keV with higher peaking (3.07). That temperature difference is the most likely cause, but I have not shown it, because the radiation and density-peaking treatments also differ. Second, v32 is a slightly different machine. Its larger minor radius (0.60 vs 0.57 m) lowers the Greenwald density at the same current, so f_G = 0.37 gives <n_e> = 2.5e20 instead of 3.1e20. Its smaller R (1.80 vs 1.85 m) and areal elongation (1.65 vs 1.75) lower tau_98. With density matched, v32 reaches Q = 7.1 against the benchmark's 8.9. The remaining gap fits the smaller R and kappa_a terms in the scaling.
- The design lesson: in this model v32 would need H98 of about 1.22, or a denser plasma, to match SPARC's published gain. Raising f_G to 0.5 is still far below the density limit and lifts Q at 25 MW from 4.2 to 5.6. beta_N stays near 1 in every case, well below typical stability limits, which matches Creely's statement that SPARC is not beta-limited.
- The sensitivity table shows the biggest weakness of a scaling-matched model. Fixing tau_E fixes the stored energy but not where it sits. Near 10 to 20 keV, D-T fusion power density scales roughly as pressure squared (Wesson 2011), so packing the same stored energy closer to the axis raises the fusion power. Q moves by about plus or minus 30% with chi shape alone. That uncertainty is about as large as the gap between my benchmark (8.9) and the published 11.
- The H98 = 0.8 curve stays above Q = 2 up to 40 MW. That is consistent with SPARC's claim that its Q > 2 mission survives degraded confinement. Creely quote H98 = 0.7 as the conservative case, which I did not run.

## Limitations

- The shape of chi (1 + 3 rho^2, edge barrier at rho 0.93) is my choice, not a physics model such as TGLF. The H98 matching fixes only its overall level. The temperature peaking (2.9 to 3.1) comes from that choice and is higher than Creely's assumed 2.5. Turbulent transport is stiff and would probably flatten the core.
- The density profile is fixed, not solved for. There is no particle transport, fuelling or helium ash build-up.
- Alphas deposit their energy where they are born. There is no slowing-down time, no radial alpha transport and no ripple or prompt loss (Module 10 studied those separately).
- Radiation is 2.25 times bremsstrahlung with Zeff = 1.5, a SPARC-calibrated shortcut, not a line-radiation calculation. With the species I list (0.85 fuel, 6% He, lumped Z = 8) Zeff would be 1.33, so the composition is not fully self-consistent.
- The ICRF deposition profile and its 50/50 electron/ion split are assumed. The real SPARC scheme heats a He-3 minority.
- The ohmic power uses Spitzer resistivity with no neoclassical correction and no bootstrap current. The q profile is not evolved and there are no sawteeth.
- The benchmark scales the v32 flux-surface shape to SPARC's R, a and kappa_a. It is not SPARC's actual equilibrium.
- Q is defined here as P_fus/P_aux. Creely's Q includes ohmic power in the denominator, so for them I also report Q_in = P_fus/(P_aux + P_ohm).

## Files

- `src/geometry.py`: flux-surface metrics from the TokaMaker equilibrium
- `src/transport.py`: the 1D solver and physics source terms
- `src/validate.py`: analytic tests, energy balance and Lawson-calculator port
- `src/run_all.py`: scan, benchmark, sensitivities, figures, results.json
- `out/results.json`, `out/validation.json`, `out/profiles_op25.npz`
- `out/fig1_profiles.png`, `out/fig2_Q_vs_Paux.png`, `out/fig3_vs_published.png`

## References

- Bosch, H.-S. and Hale, G. M. (1992). Improved formulas for fusion cross-sections and thermal reactivities. Nucl. Fusion 32, 611.
- Creely, A. J. et al. (2020). Overview of the SPARC tokamak. J. Plasma Phys. 86, 865860502. Opened: research.chalmers.se/publication/519720/file/519720_Fulltext.pdf and cambridge.org/core/journals/journal-of-plasma-physics/article/overview-of-the-sparc-tokamak/DD3C44ECD26F5EACC554811764EF9FF0
- Greenwald, M. (2002). Density limits in toroidal plasmas. Plasma Phys. Control. Fusion 44, R27.
- Huba, J. D. (2019). NRL Plasma Formulary. Naval Research Laboratory.
- ITER Physics Basis Editors et al. (1999). Chapter 2: Plasma confinement and transport. Nucl. Fusion 39, 2175 (IPB98(y,2) scaling).
- Stix, T. H. (1972). Heating of toroidal plasmas by neutral injection. Plasma Phys. 14, 367.
- Wesson, J. (2011). Tokamaks, 4th ed. Oxford University Press.
