# Module 3: Charged-particle orbits in a tokamak

Manav S. Thompson, Usage sprint, Dec 12, 2026

## Question

Which ions in a tokamak are trapped on banana orbits, how does the trapped fraction grow with inverse aspect ratio, and how well do the textbook formulas for bounce time and banana width hold once the orbit is no longer thin?

## Method

`orbits.py` follows deuterons (and one alpha particle) in a model tokamak field: a toroidal field B0 R0 / R plus a poloidal field set by a q profile q(r) = q0 + (qa - q0)(r/a)^2, on circular flux surfaces. Two integrators are used.

- **Full orbit (Boris pusher):** the exact Lorentz force, resolving every gyration (20 to 40 steps per gyro-orbit).
- **Guiding center:** parallel motion plus grad-B and curvature drifts, advanced with RK4. It skips the gyration, so it can take steps about 100 times larger.

The main device is a representative medium tokamak (R0 = 1.7 m, a = 0.5 m, B0 = 2 T, q from 1 to 4), roughly DIII-D or ASDEX Upgrade sized. It is not a reconstruction of any real discharge. `run_all.py` produces every figure and writes every number below to `results.json`.

A particle is called trapped if its parallel velocity changes sign twice (it bounces), and passing if its poloidal angle advances a full turn first. "Pitch" means v_par / v at launch.

## Validation (observed numbers)

| Check | Simulation | Exact answer | Difference |
|---|---|---|---|
| Gyrofrequency, 32 steps per orbit | | 9.584e7 rad/s | -0.32% (Boris phase error, matches the known Boris formula to 1e-15) |
| Convergence order of the frequency error | 1.98 | 2 (second-order method) | |
| Energy error after 10,000 gyro-orbits (Boris) | 2.9e-13 | 0 | at round-off |
| Energy error after 2,000 gyro-orbits (RK4, same step) | -4.5% | 0 | RK4 drifts, Boris does not |
| grad-B + curvature drift, 10 keV, 5 pitches | | analytic drift speed | under 4e-5 relative |
| Same drift at 1 MeV (rho/R = 0.05) | | | -7.5e-4 (finite Larmor radius starts to show) |
| 3.5 MeV alpha in 5.3 T, relativistic gyrofrequency | | | 4e-16 |

Conservation on a 10-bounce trapped orbit (10 keV deuteron, 40 steps per gyro-orbit, 437,930 steps):

- Energy: max relative error 3.5e-14 (full orbit), 1.5e-13 (guiding center).
- Toroidal canonical momentum P_phi: max relative error 8.3e-6 (full orbit), equal to a radial wobble of about 1 micrometre. Its error falls 4x per halving of the step (1.6e-4 at 10 steps per orbit, 2.8e-6 at 80).
- Magnetic moment mu: the raw value oscillates 1.5% within a gyration (expected, mu is only an adiabatic invariant); gyro-averaged it holds within 0.27% peak to peak and drifts -1.4e-4 over ten bounces.

## Results (observed numbers)

**One trapped and one passing orbit** (10 keV deuterons launched at r = 0.25 m, epsilon = 0.147, q = 1.75; critical pitch 0.506):

| Quantity | Full orbit | Guiding center | Formula |
|---|---|---|---|
| Bounce period, pitch 0.3 | 77.6 us | 77.6 us (ratio 0.9993) | 82.0 us thin-orbit, 81.6 us elliptic-integral, 73.8 us deeply-trapped limit |
| Banana width, pitch 0.3 | 7.57 cm | 7.58 cm (ratio 1.0015) | 7.58 cm from exact invariants; 8.37 cm first-order P_phi estimate; 4.66 cm from the scaling q rho / sqrt(eps) |
| Passing transit time, pitch 0.8 | 23.7 us | 23.7 us | 25.2 us thin-orbit |
| Passing orbit shift | 1.74 cm | 1.74 cm | 1.74 cm exact invariants; 1.43 cm first order |

**Banana width vs energy** (same launch point and pitch): width grows from 1.4 cm at 0.3 keV to 17.8 cm at 100 keV. The ratio of measured width to the first-order formula falls from 0.98 at 0.3 keV to 0.67 at 100 keV, and the ratio of bounce time to the thin-orbit formula falls from 0.99 to 0.85. At 100 keV the banana is 71% as wide as the launch radius.

**Trapped fraction vs inverse aspect ratio** (final run, Dec 12, 12:50 pm: 0.1 keV deuterons, so orbits are thin; 4,000 per point; isotropic pitch; eight values of epsilon from 0.03 to 0.29):

- Launched at the outboard midplane, the measured fraction follows sqrt(2 eps / (1 + eps)) at every point: largest gap 0.020 (2.5 sigma, at eps = 0.14), chi-squared 1.34 per point. Example: 0.234 +/- 0.007 vs 0.241 at eps = 0.03; 0.556 vs 0.552 at eps = 0.18.
- Launched uniformly over the flux surface, the measured fraction matches the exact surface-averaged integral within 3.0 sigma at every point (largest gap 0.021, at eps = 0.10).
- A least-squares fit gives f_t = 1.28 sqrt(eps) at the midplane and 0.92 sqrt(eps) over the surface. The often-quoted 1.46 sqrt(eps) is a neoclassical effective trapped fraction, a different quantity, and lies above both.
- Full-orbit spot check at eps = 0.16 (400 particles, 1 keV): full orbit and guiding center put every particle in the same class (0 disagreements). They gave 0.488 and 0.482, below the 0.525 formula; with 400 particles the 1-sigma sampling error is about 0.025, so this is about 1.5 sigma low.
- An earlier run at 1 keV with 1,500 particles per point (kept as trapped_fraction_1keV.png) agreed from eps = 0.08 upward but was 0.08 low at eps = 0.02, where 104 particles had not decided by the end of the run. Using 0.1 keV ions fixed that point.

**Trapped-passing boundary:** the measured critical pitch is not symmetric between co- and counter-moving ions, and the split grows with energy. For eps of 0.10 and above it is under 1% each way at 0.1 keV, 2 to 3% at 1 keV and 6 to 10% at 10 keV. The 0.1 keV boundary matches the formula within 4.6% everywhere.

**Cost:** for 100 trapped deuterons over 2.3 bounce times, the guiding-center code took 0.19 s against 2.13 s for the full orbit (11.3x faster, 101x fewer steps). Bounce times agreed to 1.3% and widths to 2.0% on average.

## Interpretation

- The Boris pusher is the right tool for long orbit runs: it keeps energy to round-off for 10,000 gyrations while RK4 at the same cost loses 4.5%. That is the reason PIC and orbit codes use it.
- The thin-orbit formulas for bounce time and banana width are good to a few percent only while the banana is narrow compared with its radius. By 30 to 100 keV, typical of fast ions from heating beams, the measured width is 15 to 33% below the first-order formula, so fast-ion physics needs real orbit following.
- The co/counter split of the trapping boundary is a finite-orbit-width effect: a co-moving ion drifts inward to stronger field during its bounce, and a counter-moving ion drifts outward. It grows with energy, as expected, because the orbit width grows with the Larmor radius.
- The low trapped fraction near the axis in the first run was a run-length issue: near the axis the bounce time is long and many particles had not decided by the end. Thinner, slower orbits at 0.1 keV removed it.

## Limitations

- Circular flux surfaces and a prescribed q profile; no Shafranov shift, shaping, X-point or electric field. The Module 2 equilibria could replace this field later.
- No collisions, so this says nothing about how long a particle stays trapped.
- The gyration section's numbers come from the morning version of run_all.py; the orbits, trapped and benchmark sections were rerun with the final script on Dec 12 around noon and reproduced every earlier orbit number exactly. In the benchmark the worst single particle differed by 66% in bounce time and 108% in width. A full rerun of the orbits and benchmark sections (Dec 12, 12:35 pm, which reproduced every earlier orbit number exactly and produced fo_vs_gc.png) shows the outliers are the two or three particles launched at pitch about 0.05, the most deeply trapped ones, not particles near the trapped-passing boundary. A likely cause is that their parallel velocity stays so close to zero that the bounce-detection step is unreliable, but this has not been checked.

## Next steps

- Check bounce detection for deeply trapped particles (pitch under 0.1).
- Load a Module 2 equilibrium and redo the trapped fraction in a shaped plasma.
- Add pitch-angle scattering to estimate the collisional detrapping rate.
