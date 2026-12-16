# Module 6 addendum: field-strength scan and the upper hybrid energy drift

Follow-up to writeup.md, testing open issues 1 and 2. Code: addendum.py (uses pic2d.py and run_all.py unchanged except that `run_cold_oscillation` now takes grid size, particles per cell and amplitude as arguments). Numbers are in results.json under "addendum".

## 1. Does the full PIC m = 6 excess shrink as omega_p / omega_c falls?

**Method.** I reran the full Boris PIC diocotron case with the same strip, grid (512 x 256, dx = 1), 131,072 particles, seed and fit as before. The fit was the growing plus decaying root fit, from t = 0 until the largest ripple reaches 0.01 a, which happens at t omega_D = 14.5 to 14.8 in every run. Runs stop at t omega_D = 22. I kept omega_c dt = 0.5 for the gyration. A run at omega_c = 5 with dt halved checks that the time step is not the cause. Runtimes were 40 s, 79 s and 306 s.

**Observed.** Growth rates (gamma / omega_D), with the difference from the guiding-center result (0.16204, 0.18786, 0.17958, 0.14364 for m = 3 to 6):

| Run | (omega_p/omega_c)^2 | m = 3 | m = 4 | m = 5 | m = 6 |
|---|---|---|---|---|---|
| omega_c = 5, dt = 0.1 (original) | 0.04 | 0.16273 (+0.43%) | 0.19004 (+1.16%) | 0.18392 (+2.42%) | 0.15201 (+5.83%) |
| omega_c = 5, dt = 0.05 | 0.04 | 0.16271 (+0.41%) | 0.19003 (+1.15%) | 0.18391 (+2.41%) | 0.15201 (+5.83%) |
| omega_c = 10, dt = 0.05 | 0.01 | 0.16223 (+0.12%) | 0.18843 (+0.30%) | 0.18074 (+0.64%) | 0.14587 (+1.55%) |
| omega_c = 20, dt = 0.025 | 0.0025 | 0.16208 (+0.02%) | 0.18801 (+0.08%) | 0.17989 (+0.17%) | 0.14427 (+0.44%) |

The error against periodic-box theory for m = 6 went from +4.98% (omega_c = 5) to +0.74% (omega_c = 10) to -0.37% (omega_c = 20). Across m = 3 to 6 the largest error against theory went from 4.98% to 1.32% to 1.73%. At omega_c = 20 every mode was within 1.73% of theory, the same spread as the guiding-center run (1.9%). Total energy changed by at most 0.0017% in each of the new runs.

**Interpretation.** The m = 6 excess does shrink, and it shrinks the way a finite omega_p / omega_c effect should. Each halving of omega_p / omega_c (a factor 4 in (omega_p / omega_c)^2) cut the PIC minus guiding-center difference by a factor of 3.5 to 3.8 for m = 6. The other modes follow the same pattern with smaller differences, and the difference grows with m. Halving dt at omega_c = 5 changed nothing beyond the fourth decimal place, so the time step is not the cause. The excess is real physics that the guiding-center model leaves out, most likely the polarization drift and finite gyration effects, which are order (omega_p / omega_c)^2 = 4% at omega_c = 5. The leftover 1 to 2% scatter at omega_c = 20 matches the guiding-center run and is the grid-resolution error already seen in the main writeup.

## 2. Upper hybrid energy drift

**Method.** I repeated the three upper hybrid validation runs with dt halved (0.05 to 0.025). Halving dt did not help, so for omega_c = 1 I ran three single-change probes: 64 particles per cell instead of 16, half the cell size (128 x 128 grid, still 16 per cell), and half the seeded amplitude.

**Observed.** Largest change in total energy over t omega_p = 100:

| Run | omega_c = 0.5 | omega_c = 1 | omega_c = 2 |
|---|---|---|---|
| dt = 0.05 (original) | 1.53% | 2.19% | 1.51% |
| dt = 0.025 | 1.59% | 2.20% | 1.52% |

| omega_c = 1 probe (dt = 0.05) | Energy drift |
|---|---|
| original (64 x 64, 16 per cell, delta n / n = 0.01) | 2.19% |
| 64 particles per cell | 1.13% |
| dx halved (128 x 128) | 0.38% |
| delta n / n halved to 0.005 | 1.42% |

With dt halved, the frequency errors against discrete-scheme theory also fell. For omega_c = 2 they went from about -0.127% to -0.031% to -0.033%, and all nine mode and field combinations were within 0.034%.

**Interpretation.** The drift is not a time-step error. It falls by about 2 times with 4 times more particles per cell and by about 6 times with half the cell size, so it looks like a spatial-grid effect. The likely cause is aliasing or grid heating in the momentum-conserving CIC scheme, which does not conserve energy exactly. The seeded energy is tiny (about 33 code units), so this is a small absolute change. I did not test an energy-conserving scheme to confirm the cause. The small leftover frequency error against discrete theory at omega_c = 2 in the original runs was the time step, since it shrank about 4 times when dt was halved.

## Updated open issues

* Issue 1 is resolved. The m = 6 excess is a finite omega_p / omega_c effect that goes away as the field gets stronger.
* Issue 2 is narrowed down but not fully resolved. The drift comes from spatial resolution and particle count, not dt, and its exact mechanism is unconfirmed.
