# Module 6: a 2D electrostatic PIC code and the diocotron instability

Manav S. Thompson, fusion portfolio, December 2026

## Question

Can a small 2D electrostatic particle-in-cell (PIC) code with a magnetic field reproduce the textbook plasma frequencies, and then measure the growth rate of a real magnetized instability (the diocotron instability of an electron strip in a strong B field) well enough to match linear theory mode by mode?

## Method

**Code (pic2d.py).** 2D3V electrostatic PIC in normalized units (time in 1/omega_p, electrons with q/m = -1, eps0 = 1). Periodic box, cloud-in-cell deposition and interpolation, FFT Poisson solve using the finite-difference Laplacian and centered gradient, leapfrog time step with the Boris rotation for a uniform B0 along z. Ions are a fixed uniform background (the k = 0 Fourier mode is dropped). A second mover, `GuidingCenter2D`, moves particles with the E x B drift only (second-order midpoint step); this is the strong-field limit.

**Validation runs.** 64 x 64 grid, dx = 1, 65,536 particles on a quiet lattice (16 per cell), cold, dt = 0.05, run to t omega_p = 100. Three Fourier modes, (1,0), (1,1) and (2,3), are seeded at delta n / n = 0.01. With B = 0 they should oscillate at omega_p. With B0 along z (k perpendicular to B) they should oscillate at the upper hybrid frequency sqrt(omega_p^2 + omega_c^2); this was run for omega_c = 0.5, 1 and 2. Frequencies come from a cosine fit (checked with an FFT peak). Each is compared with the continuum value and with the frequency the discrete scheme itself should give (CIC shape factor, finite-difference operators and leapfrog correction).

**Diocotron study.** An electron strip |y - Ly/2| < a, with a = 8 cells and uniform density n_s = 1 inside, in a 512 x 256 box (512 x 256 cells, dx = 1), B0 along z, 131,072 particles on a quiet lattice. The strip edges are rippled with modes m = 1 to 8 (k = 2 pi m / Lx), each at amplitude 0.001 a with random phases. Time is measured in 1/omega_D, where omega_D = omega_p,s^2 / omega_c is the diocotron frequency. Runs:

| Run | Mover | Grid | Particles | Length | Runtime |
|---|---|---|---|---|---|
| gc | guiding center, omega_D = 1 | 512 x 256 | 131,072 | t omega_D = 70 | 42.7 s |
| pic | full Boris PIC, omega_c = 5 omega_p | 512 x 256 | 131,072 | t omega_D = 60 | 59.3 s |
| gc_fine | guiding center, half the cell size, half dt | 1024 x 512 | 524,288 | t omega_D = 40 | 211.9 s |
| gc_m1, gc_m2, gc_m7 | guiding center, one mode seeded alone | 512 x 256 | 131,072 | t omega_D = 80 | 42 to 44 s each |

The edge ripple amplitude eta_m(t) is measured from the m-th x-Fourier component of the density. The growth rate gamma is fit two ways: (1) a straight line through ln(eta_m) for t omega_D between 4 and 16, and (2) a "growing plus decaying root" fit, |c+ e^{gamma t} + c- e^{-gamma t}|, from t = 0 until the largest ripple reaches 0.01 a (t omega_D about 15). The second fit is needed because the seeded ripple is not a pure eigenmode, so early on it contains the decaying root too. Theory is the two-interface (Rayleigh vorticity strip) dispersion relation, solved for the actual y-periodic box with its uniform neutralizing background; the classic infinite-plane formula gamma^2 = (omega_D^2/4)[exp(-4ka) - (1 - 2ka)^2] is shown for comparison. Total compute for everything was about 9 minutes on a 2-core cloud CPU.

## Validation (observed numbers)

Cold plasma oscillation, B = 0 (theory omega = omega_p = 1):

| Mode | k dx | Measured omega | Error vs omega_p | Error vs discrete-scheme theory |
|---|---|---|---|---|
| (1,0) | 0.098 | 0.998924 | -0.11% | +0.002% |
| (1,1) | 0.139 | 0.998062 | -0.19% | -0.004% |
| (2,3) | 0.354 | 0.986435 | -1.36% | -0.030% |

Upper hybrid oscillation, k perpendicular to B (theory sqrt(1 + omega_c^2)):

| omega_c | Theory | (1,0) measured | (1,1) measured | (2,3) measured | Largest error vs continuum | Largest error vs discrete theory |
|---|---|---|---|---|---|---|
| 0.5 | 1.118034 | 1.117011 | 1.116244 | 1.106190 | -1.06% (2,3) | -0.013% |
| 1.0 | 1.414214 | 1.413209 | 1.412585 | 1.404734 | -0.67% (2,3) | -0.036% |
| 2.0 | 2.236068 | 2.233901 | 2.233499 | 2.228444 | -0.34% (2,3) | -0.127% |

Energy and momentum: total energy changed by at most 0.26% (B = 0) and 1.51%, 2.19% and 1.51% (omega_c = 0.5, 1, 2) over t omega_p = 100. Total momentum stayed at 0.0 to printed precision in the B = 0 run.

Diocotron runs: field energy (the conserved quantity of the guiding-center model) changed by at most 0.032%; total energy in the full PIC run changed by at most 0.033%.

## Results (observed numbers)

Growth rates gamma / omega_D, growing plus decaying root fit:

| m | k a | Theory (periodic box) | Guiding center | Error | Full PIC (omega_c = 5) | Error | Guiding center, dx = 0.5 | Error |
|---|---|---|---|---|---|---|---|---|
| 3 | 0.295 | 0.16389 | 0.16204 | -1.13% | 0.16273 | -0.71% | 0.16314 | -0.45% |
| 4 | 0.393 | 0.18598 | 0.18786 | +1.01% | 0.19004 | +2.18% | 0.18516 | -0.44% |
| 5 | 0.491 | 0.18305 | 0.17958 | -1.90% | 0.18392 | +0.47% | 0.18311 | +0.03% |
| 6 | 0.589 | 0.14480 | 0.14364 | -0.80% | 0.15201 | +4.98% | 0.14395 | -0.58% |

* Mean absolute error for m = 3 to 6: 1.21% (guiding center), 2.08% (full PIC), and under 0.6% for every mode at half the cell size.
* Slow modes seeded one at a time (guiding center): m = 1 gave gamma = 0.05818 vs theory 0.05861 (-0.73%); m = 2 gave 0.11895 vs 0.11983 (-0.73%).
* In the multi-mode runs the same root fit failed for m = 1 and 2 (+153% and +15% in the guiding-center run). The simple straight-line fit gave 0.05919 (+1.0%) and 0.11495 (-4.1%).
* The simple straight-line fit for m = 3 to 6 was off by -7.3% to +3.8% (guiding center) and -6.6% to +8.6% (full PIC).
* m = 7 (k a = 0.687, beyond the sharp-edge cutoff k a = 0.672 for this box) seeded alone: the ripple stayed between 0.0027 a and 0.0044 a from t omega_D = 10 to 50, with a fitted slope of -0.0038 for t omega_D = 15 to 50. After about t omega_D = 50 other modes that had grown from round-off noise (largest 0.0002 a at t omega_D = 50) began to feed it.
* Nonlinear stage: in the guiding-center run the fastest ripple (m = 4) grew by a factor of 836 to 0.84 a by t omega_D = 44.6. In the full PIC run m = 5 reached 1.18 a by t omega_D = 48.1. The density snapshots show the strip rolling up into 5 vortices by t omega_D = 55, which are distorting and interacting by t omega_D = 70.
* Full PIC kinetic energy rose from 3035 to 8034 (code units) while total energy stayed within 0.033%.

## Interpretation

The validation says the field solve, the particle push and the Boris rotation are doing what they should. The frequency errors versus the continuum value grow with k dx (up to 1.4% at k dx = 0.35), but against the frequency the discrete scheme is supposed to give they shrink to 0.13% or less, so these errors are the expected grid dispersion and not bugs. The upper hybrid runs show the magnetic field enters correctly at three field strengths.

For the diocotron study, once the decaying root is fitted out, the measured growth rates follow the periodic-box theory curve across the whole unstable band, including the peak (theory: k a = 0.43, gamma = 0.188 omega_D) and the drop toward the cutoff. Halving the cell size brought all four well-resolved modes within 0.6%, which suggests the 1 to 2% scatter at dx = 1 is mostly resolution (the strip is only 16 cells wide) and not a flaw in the method. The m = 7 run behaves like a neutral (non-growing) mode, which agrees with the theory's cutoff, and it shows why a naive fit can mislead: the simple straight-line fit gave m = 7 an apparent growth of 0.077 from the start-up transient alone.

The fact that the box-corrected theory matches much better than the infinite-plane formula (which is 46% higher at m = 1 and 13% lower at m = 6) is worth noting: with a periodic box and a uniform neutralizing background, the background charge changes the flow speed at the strip edges, and the simulation picks that up.

The full PIC run with omega_c = 5 omega_p agrees with the guiding-center run to within about 2% on average for m = 3 to 6, so the E x B drift picture captures the instability at this field strength. The largest PIC difference (+5% at m = 6) may come from finite omega_p / omega_c (gyration and polarization drift effects of order (omega_p / omega_c)^2 = 4%), but this was not tested with a second field strength.

## Limitations

* Only one strip width (a = 8 cells) and one full-PIC field strength (omega_c = 5) were run. The +5% PIC error at m = 6 is not explained.
* The two-root fit assumes Re omega = 0 in the strip frame; it failed for m = 1 and 2 in the multi-mode runs because their e-folding times (8 to 17 / omega_D) are not short compared with the time before faster modes feed them. Those two modes needed separate single-mode runs.
* Ions are an immobile background and there is no wall or conductor, so this is a periodic strip, not a cylindrical Penning-trap column. The theory used was matched to that geometry.
* Total energy in the cold upper hybrid validation drifted by up to 2.2% over t omega_p = 100 (it grows steadily, see validation_upper_hybrid.png panel c). The seeded energy is very small, so this may be a small absolute error, but the cause was not tracked down.
* The nonlinear stage (vortex merger) was only looked at, not measured.
* The oblique two-stream study set up in the code (run_two_stream, gamma_kinetic) was not run or analysed in this module.

## Next steps

1. Repeat the full PIC run at omega_c = 2.5 and 10 to see whether the m = 6 difference scales like (omega_p / omega_c)^2.
2. Vary the strip width to test the k a scaling directly, and add a conducting wall to compare with the cylindrical Penning-trap diocotron mode.
3. Measure vortex merger times in the nonlinear stage.
4. Finish the oblique two-stream study already coded (2D growth rate vs angle, compared with the kinetic dispersion relation).
5. Port the array module to CuPy for larger runs on a GPU.
