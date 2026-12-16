# Module 1: Build Your Own Tokamak (TokaMaker)

Manav S. Thompson, Usage sprint, Dec 12, 2026

## Question

Columbia's Build Your Own Tokamak project asks a student to design a tokamak cross-section with TokaMaker, a free-boundary Grad-Shafranov solver: pick a device, hit its size, shape, beta and inductance targets, keep the edge safety factor between 2 and 4, keep every coil under 2 times the plasma current, and keep the vertical instability slow enough for feedback (gamma times tau_W under 2). Can that be done in the cloud with the current TokaMaker release, how close does the official ITER example get to ITER's published design, and how do elongation and triangularity trade off on one fixed machine?

## Method

- **Software:** OpenFUSIONToolkit 26.9 from PyPI (prebuilt Linux wheel) plus the Triangle mesher, so no compiler and no GitHub download were needed (`INSTALL.md`). The notebook's calls still work with three deprecation warnings.
- **ITER comparison:** `scripts/iter_baseline.py` reproduces OFT's own ITER example (real ITER coil set and vessel, 4,762-point mesh). `scripts/iter_tune.py` reruns it at Ip = 15 MA over 12 combinations of on-axis pressure and current-profile shape.
- **Design exercise:** `scripts/byot.py` follows the Colab template cell by cell (same 0.15 m mesh, eight 0.3 m square coils, 4 cm vessel with resistivity 6.9e-7 ohm m, same constraint weights and stability recipe). It adds automatic tuning of pressure (for beta_p) and the FF' exponent (for l_i), a check of all nine project goals, and a shaping scan that re-solves on one fixed machine.
- **Shaping scan:** the final ITER-target machine (design v7) held fixed; target elongation 1.5, 1.6, 1.7, 1.85 times target triangularity 0, 0.15, 0.3, 0.49; Ip = 15 MA and fixed profiles.
- **Own design:** a negative-triangularity device at the MANTA targets from the project slides (R0 4.55 m, a 1.2 m, kappa 1.4, delta -0.5, beta_p 0.75, l_i 1.15, B0 11 T), 10 MA.

## Validation: ITER example vs published ITER (observed numbers)

Published values from the ITER Physics Basis (Shimada et al. 2007) for the 15 MA, Q = 10 baseline.

| Quantity | TokaMaker ITER example | Published ITER |
|---|---|---|
| Major radius R0 | 6.22 m | 6.2 m |
| Minor radius a | 1.98 m | 2.0 m |
| Elongation at the 95% surface | 1.70 | 1.70 |
| Triangularity at the 95% surface | 0.32 | 0.33 |
| Elongation, separatrix | 1.87 | 1.85 |
| Triangularity, separatrix | 0.47 | 0.49 |
| Lower X-point | (5.15, -3.40) m | target (5.125, -3.40) m |
| Plasma current | 15.6 MA (example's setting) | 15 MA |
| q95 | 2.76 at 15.6 MA | 3.0 |
| q95 at 15 MA (12-case profile scan) | 2.88 to 2.97 | 3.0 |
| l_i(3) at 15 MA, closest case | 0.81 (beta_p 0.62, beta_N 1.68) | 0.85 (beta_N 1.8) |
| Plasma volume | 820 m^3 | about 830 m^3 |

The solve converges in 24 nonlinear iterations (0.3 s). Every shape number is within 0.03 of the design value, and at the design current q95 comes within 1% to 4% of 3.0.

## Results: design exercise (observed numbers)

**ITER targets on the notebook's simple 8-coil machine.** It took seven designs. Versions 1 to 6 each missed one or two goals, almost always elongation (the plasma came out too tall or too short as the top and bottom coils PF_1 and PF_2 moved). Version 7, with a flatter D-shaped vessel and PF_1/PF_2 at R = 5.25 m, Z = +/-4.22 m, met all nine goals:

| Goal | Target | Design v7 |
|---|---|---|
| R0 | 6.2 m | 6.20 m |
| a | 2.0 m | 2.00 m |
| kappa | 1.85 | 1.94 |
| delta | 0.49 | 0.51 |
| beta_p | 0.5 | 0.50 |
| l_i | 1.0 | 0.99 |
| q95 | 2 to 4 | 3.17 |
| Largest coil current | under 2 Ip | 0.46 Ip |
| gamma * tau_W | under 2 | 0.98 (growth rate 9.4 /s, wall time 0.10 s) |

**Own design: negative triangularity at MANTA targets.** The first try (v1) met 6 of 9 goals: elongation came out 1.56 (target 1.4), triangularity -0.60 (target -0.5), and the largest coil carried 2.02 Ip. Aiming the boundary constraint at a softer shape (kappa 1.25, delta -0.40) while scoring against the real targets fixed all three. Design v3 met all nine: R0 4.55 m, a 1.19 m, kappa 1.44, delta -0.53, beta_p 0.75, l_i 1.17, q95 2.28, largest coil 1.09 Ip (PF_3 and PF_4 at -10.9 MA), gamma * tau_W 0.85, diverted, volume 157 m^3.

**Second own design: SPARC targets** (R0 1.85 m, a 0.57 m, kappa 1.97, delta 0.54, beta_p 1.0, l_i 0.85, B0 12.2 T, 8.7 MA; added Dec 12, 1:30 pm). It took 32 tries on a scaled-down 8-coil machine. The path, in observed numbers:

- v1 to v11: elongation never got above 1.85, and each push toward it raised gamma * tau_W (best, v10, met 7 of 9 with kappa 1.85 and gamma * tau_W 2.003, just past the limit). Raising the pressure-profile exponent (1.5 to 3.0) brought l_i from 1.37 down to 0.86; the FF' exponent alone could not. The most extreme boundary aim (v11) did not converge.
- v12 to v14: a closer vessel wall (minor radius 0.66 m instead of 0.72 m) cut gamma * tau_W from 2.003 to 1.04 with the same coils and shape; only elongation (1.84) still missed.
- v15 to v29: moving the outer coil pair (PF_5/PF_6) up raised elongation but lowered triangularity (for example kappa 1.89, delta 0.33 at Z = +/-1.0 m; kappa 1.87, delta 0.48 at Z = +/-0.68 m).
- v30 to v32: pulling the upper outboard coils (PF_3/PF_4) inward toward R = 1.85 to 1.95 m raised triangularity to 0.50 to 0.51 without losing elongation. All three met 9 of 9.

| Goal | Target | Design v32 |
|---|---|---|
| R0 | 1.85 m | 1.80 m |
| a | 0.57 m | 0.60 m |
| kappa | 1.97 | 1.88 (4.6% low, inside the 5% band) |
| delta | 0.54 | 0.51 |
| beta_p | 1.0 | 1.00 |
| l_i | 0.85 | 0.86 |
| q95 | 2 to 4 | 3.60 |
| Largest coil current | under 2 Ip | 0.85 Ip |
| gamma * tau_W | under 2 | 1.36 |

**Shaping scan on the fixed v7 machine** (15 of 16 cases solved; kappa 1.85 with delta 0.3 returned no valid shape):

- Achieved elongation came out between 0.03 below and 0.22 above the target; the largest overshoots (0.13 to 0.22) were all in diverted cases.
- Achieved triangularity did not: target 0 gave -0.10 to -0.14; target 0.15 gave 0.06 to 0.19; target 0.3 gave 0.42 to 0.43 and the plasma jumped to a diverted shape. Every case with target delta of 0.3 or more was diverted; every case below was limited.
- gamma * tau_W rose with elongation in every row: from 0.54 to 1.18 at target delta 0, and from 0.74 to 0.98 at delta 0.49. All 15 stayed under the project limit of 2.
- q95 at 15 MA ranged from 2.37 (kappa 1.82, delta -0.10) to 3.44 (kappa 1.58, delta 0.19). It rose with elongation for the two diverted rows and fell for the two limited rows.
- Largest coil current stayed between 0.26 and 0.56 Ip.

## Interpretation

- TokaMaker on the real ITER geometry reproduces the published shape almost exactly, which mainly checks that the code, the mesh and my shape analysis are set up correctly. The q95 gap (2.88 to 2.97 vs 3.0) is small and depends on the assumed profiles, which I set by hand and did not fit to ITER's.
- On the notebook's simple machine, eight coils is few enough that shape is hard to control: moving one coil pair changes elongation and triangularity together, which is why it took seven tries. The shaping scan shows the same thing from the other side. This machine cannot make every shape it is asked for, and it falls into either a diverted or a limited shape rather than anything in between.
- The vertical stability trend is the one the slides predict: a taller plasma is more vertically unstable, so it needs a closer wall or faster feedback. On this machine there was still room (worst case 1.18, limit 2).
- The opposite q95 trends in diverted and limited rows are probably because q95 depends strongly on whether the 95% surface sits near an X-point. I have not checked that directly.
- SPARC's shape was the hardest of the three on an 8-coil teaching machine. Elongation and vertical stability pulled against each other until the wall moved closer, which is the trade-off the slides describe; after that, elongation and triangularity pulled against each other through the outer coils. Elongation still sits near the edge of the 5% band.
- Negative triangularity was easy to reach with this coil set and gave low coil currents, but q95 at 10 MA (2.28) sits near the lower edge of the allowed band, so this design has little current margin.

## Limitations

- Fixed-boundary-style isoflux targeting with hand-set profile shapes; no transport, no current drive, no ITER kinetic profiles.
- The 8-coil notebook machine is a teaching model, not a real coil set, and coil limits are scored only against 2 Ip, not real engineering current density.
- Vertical stability uses the notebook's recipe (tau_W from the second wall eigenvalue) and was not checked against an independent method.
- One scan case (kappa 1.85, delta 0.3) failed to return shape metrics; I did not investigate why.

## Next steps

- Compare coil currents and stability margins across the three designs (ITER-like v7, negative triangularity v3, SPARC v32).
- Use a Module 2-style q profile to look at how q95 depends on the X-point, testing the explanation above.
- Repeat the shaping scan with a ninth coil to see how much shape control one coil adds.

## Sources

- Columbia Fusion Research Center, Build Your Own Tokamak: https://fusion.columbia.edu/build-your-own-tokamak
- Shimada et al. (2007), Progress in the ITER Physics Basis, Chapter 1, Nuclear Fusion 47, S1.
- Hansen et al., TokaMaker, Open FUSION Toolkit: https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit
