# Build Your Own Tokamak: project brief

Module 1 of Manav Thompson's fusion physics portfolio.

## Where the materials came from

| Item | Location | How it was read |
|---|---|---|
| Project page | https://fusion.columbia.edu/build-your-own-tokamak | fetched 2026-12-12 |
| Slide deck "Build Your Own Tokamak Project" | https://docs.google.com/presentation/d/11rVUknE0qj7iU1jZclTq1Vek-pToGMcsYvX4draRPJ0 | exported as plain text through the Google Drive connector (full text, 12.2 KB) |
| Colab template "Build_your_own_tokamak.ipynb" | https://colab.research.google.com/drive/177D50Hl7DANuZPpodfOWv0uFYpdehy5b | downloaded through the Google Drive connector (56 cells, 664 KB with outputs) |

The page describes the project as "a public introductory coding project to learn about tokamaks", meant to introduce students new to plasma physics to tokamak confinement and to the computational tools used in fusion device design and optimization. The instructions are: read the slide deck, then make your own copy of the Colab template and work through it. There is also a feedback Google Form.

## What the slide deck teaches (in order)

1. Why fusion: carbon-free, on-demand, short-lived activation, no meltdown risk.
2. D-T fusion: the mass defect becomes kinetic energy, mostly carried by the neutron.
3. Fusion needs a plasma; charged particles follow field lines, so magnetic fields can confine them.
4. Tokamak basics: a torus with a toroidal field B_T (from external coils, treated as one number) and a poloidal field B_p (from current driven in the plasma, I_p). Poloidal field (PF) coils push or pull the plasma to shape it.
5. Nested flux surfaces and axisymmetry mean the whole device can be studied in one R-Z cross-section.
6. Force balance (magnetic force equals pressure gradient force, in toroidal geometry) gives the Grad-Shafranov equation, solved for the poloidal flux psi, whose contours are the flux surfaces. Its source terms are the pressure gradient p'(psi) and FF'(psi), where F = R B_phi relates to the toroidal field.
7. Design metrics used in the project:
   - Device size: major radius R0 and minor radius a.
   - Shaping: elongation kappa and triangularity delta.
   - Plasma beta (pressure over magnetic pressure); the project uses poloidal beta beta_p.
   - Internal inductance l_i (peaked current gives high l_i, broad current gives low l_i).
   - Safety factor q; the slides say an edge q below 2 is unstable and q rises when I_p is lowered.
   - Coil currents should be minimized (engineering current density limits).
   - Vertical stability: any plasma with kappa > 1 can drift up or down exponentially; a nearby conducting vacuum vessel slows this through Faraday's law.
8. TokaMaker: a free, open-source Grad-Shafranov solver (Fortran core, Python interface) that solves on a finite element mesh, part of the Open FUSION Toolkit (OFT).
9. TokaMaker workflow: build device model, set shape targets, set global parameters, set pressure and current profiles, run solver, analyze equilibrium, assess coil currents.

## Device choices given in the slides

Students pick one device and try to recreate it (or research their own).

| Parameter | ITER | SPARC | MANTA |
|---|---|---|---|
| B_T (T) | 5.3 | 12.2 | 11 |
| R0 (m) | 6.2 | 1.85 | 4.55 |
| a (m) | 2.0 | 0.57 | 1.2 |
| kappa | 1.85 | 1.97 | 1.4 |
| delta | 0.49 | 0.54 | -0.5 |
| l_i | 1.0 | 0.85 | 1.15 |
| beta_p | 0.5 | 1.0 | 0.75 |

MANTA is a negative-triangularity pilot plant design from a joint Columbia and MIT design course.

## Project goals (from the "Project Goals" slide, lightly paraphrased)

1. Match the target R0.
2. Match the target a.
3. Match the target triangularity delta.
4. Match the target elongation kappa.
5. Match the target poloidal beta beta_p.
6. Match the target internal inductance l_i.
7. Adjust plasma current I_p so the edge safety factor q95 is between 2 and 4.
8. Move PF coils so no coil carries more than 2 times I_p.
9. Reshape the vacuum vessel until the feedback capability parameter gamma*tau_W (vertical growth rate times wall time) is below 2.

## What the Colab notebook makes you do, step by step

1. Setup: import numpy and matplotlib, download the OFT v1.0.0-beta6 Linux tarball from GitHub releases, import TokaMaker, gs_Domain, create_isoflux, create_power_flux_fun, OFT_env. Defines a helper resize_polygon() that thickens a polygon into a wall.
2. Mesh resolution (do not change): plasma, coil and vessel cells 0.15 m, air 0.25 m.
3. Target shape (edit): major_radius, minor_radius, elongation, triangularity, turned into 30 target boundary points with create_isoflux().
4. Vacuum vessel (edit): a polygon of (R,Z) points (default is a 4 m by 6 m rectangle), thickened by 4 cm, resistivity 6.9e-7 ohm m.
5. PF coils (edit): exactly 8 coils, each a 0.3 m by 0.3 m square at a chosen (R,Z). Plot to check they are outside the vessel.
6. Regions and mesh (do not change): air, vv (conductor), plasma, PF_1 to PF_8; build the triangular mesh with Triangle.
7. Create the TokaMaker object, load the mesh and regions.
8. Set B0 and R0 (edit); F0 = B0*R0 sets the vacuum toroidal field.
9. Global targets (edit): Ip_target and p_core_target (on-axis pressure). Tune Ip for q95 and pressure for beta_p.
10. Profiles (edit): FF' and p' of the form ((1 - psi_hat)^alpha)^gamma via create_power_flux_fun(). Tune alpha and gamma to hit l_i.
11. Shape targets (do not change): set_isoflux() on the 30 boundary points, weight 5 each.
12. Coil regularization (do not change): each coil pulled weakly toward zero current (weight 0.1).
13. Solve: init_psi() with the target shape, then solve().
14. Analyze: plot machine, flux and constraints; print_info() (current centroid, elongation, triangularity, q95, beta_p, l_i); get_stats().
15. Coil currents: plot |I_coil| against the 2 I_p limit.
16. Vertical stability: eig_td() gives the growth rate gamma of the vertical mode, eig_wall() gives the wall's eddy current decay rates and the notebook takes tau_W as 1 over the second one; print gamma*tau_W and redesign the vessel if it is above 2.

## How this module covers it

- Install TokaMaker locally (INSTALL.md) instead of using Colab.
- Run the official ITER baseline equilibrium example (real ITER coil set and vessel) and compare its shape and global parameters with published ITER values.
- Do the notebook's design exercise with the notebook's own 8-coil, simple-vessel model: hit the ITER targets from the slides (all 9 goals), then make a variant of my own, and run a shaping scan over kappa and delta.

## Notes on software versions

The notebook was written for OFT v1.0.0-beta6. The current release on PyPI is OpenFUSIONToolkit 26.9 (installed here). The same calls still work, with these differences: solve() now returns an equilibrium object instead of an error flag, and set_isoflux(), eig_td() and eig_wall() print deprecation warnings (their new names are set_isoflux_constraints(), compute_linear_stability() and compute_wall_modes()).
