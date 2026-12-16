# Module 16: Sawteeth in a 1D cylinder built from the Module 2 plasma

Manav S. Thompson

## Question

My Module 2 ITER-like equilibrium has q0 = 0.875, so its core sits below q = 1 and should be unstable to the m = 1, n = 1 internal kink. Real tokamaks answer this with sawteeth (first seen by von Goeler, Stodiek and Sauthoff, 1974): the core temperature ramps up slowly, then crashes in a fraction of a millisecond. I asked three things. (1) If the Module 2 core reconnects completely, as in Kadomtsev's (1975) model, how far out does the mixing reach, what q and temperature profiles are left, and are flux, current and energy conserved? (2) After a crash, how long does resistive current diffusion take to pull q0 back below 1, and how does that compare with the textbook time mu0 r1^2 / eta? (3) What does a train of several cycles look like?

## Method

**Cylinder.** I re-ran the Module 2 Grad-Shafranov solver (R0 = 6.2 m, a = 2.0 m, B0 = 5.3 T, Ip = 15 MA, kappa = 1.7, delta = +0.33; 8 s) and mapped q(psiN) onto an area-equivalent radius rho = sqrt(A/pi), where A is the cross-section area inside each flux surface. The boundary maps to a_eq = 2.589 m and q = 1 sits at rho = 0.986 m. In the cylinder, B_theta = r B0 / (R0 q), poloidal flux psi has dpsi/dr = B_theta, and the total current is held fixed. The current that gives the Module 2 q in a straight cylinder is 8.53 MA, not 15 MA, because the cylinder has no shaping or toroidal effects; I kept q, not Ip.

**Kadomtsev reconnection (Kadomtsev 1975).** The m = n = 1 helical flux is psi*(r) = psi(r) - psi(0) - B0 r^2 / (2 R0), so dpsi*/dr = B_theta (1 - q). It rises from 0 to a maximum at r1 (q = 1) and falls back to 0 at the mixing radius r_mix. Each inner surface (r_in < r1) merges with the outer surface (r1 < r_out < r_mix) of the same psi*, and the merged surface encloses the difference in area: r_new^2 = r_out^2 - r_in^2. The new q comes from the new psi* through B_theta = dpsi*/dr + r B0/R0. The temperature on a merged surface is the area-weighted mix of the two shells that formed it (uniform density), which conserves thermal energy. I parameterize the levels by r_in = r1 (1 - s^2) so the map stays smooth near r1.

**Resistive ramp.** Between crashes, dpsi/dt = (eta/mu0)(1/r) d/dr(r dpsi/dr), Crank-Nicolson in time, second-order finite differences, 600 radial points, with eta from Spitzer parallel resistivity, Z = 1, lnLambda = 17 (Spitzer and Harm 1953; numerical form eta = 5.2e-5 lnLambda / Te[eV]^1.5 Ohm m from the NRL Plasma Formulary, Huba 2019). No neoclassical (trapped-particle) correction.

**Assumed temperature.** Te(r) = 1 + 19 (1 - (r/a_eq)^2)^alpha keV, so Te0 = 20 keV and Te(edge) = 1 keV. I chose alpha = 2.112 so that the Spitzer steady state (uniform electric field, j proportional to Te^1.5) at 8.53 MA has q0 = 0.875, the Module 2 value. That relaxed state has q = 1 at r1 = 0.768 m, so its current is more peaked than Module 2's even though q0 matches. Between crashes, Te follows dT/dt = chi (1/r) d/dr(r dT/dr) + S with chi = 1 m^2/s (assumed) and a fixed source S that makes the assumed profile the steady state. The resistivity uses the evolving Te.

**Trigger.** A crash happens whenever q0 < 1 - dq. I use dq = 0.05 as the base case and also run 0.02 and 0.08. The cycle runs start from the relaxed steady state, which has q0 = 0.875 < 1, so the first crash happens at t = 0.

## Validation

(a) **Conservation in the Module 2 crash** (1200 radial points). The area enclosed by each psi* level before and after reconnection differs by at most 9.5e-6 of r_mix^2. The total current is unchanged (relative change 0, because nothing outside r_mix moves). Thermal energy inside r_mix, summed over the reconnection map, changes by 2.4e-10. On the radial grid the change is -3.5e-4, because the post-crash temperature has a 4.8 keV jump at r_mix that falls inside one grid cell.

(b) **Parabolic current, j = j0 (1 - r^2/a^2).** For this profile, psi* is proportional to (1 - q0) r^2 / 2 - r^4 / (8 a^2). It vanishes at r^2 = 4 a^2 (1 - q0) = 2 r1^2, so r_mix = sqrt(2) r1 exactly. Working the same map through by hand gives the analytic post-crash profile q_new = 1 / (1 - r^2 / (8 a^2 q0)). Across q0 = 0.8, 0.9, 0.95 and N = 200, 400, 800, the numerical r_mix matched to a relative error of 5e-10 or better, and r_mix/r1 = 1.41421. The post-crash q matched the analytic curve to 2.5e-7 at N = 800, with q0_post = 1.000000.

(c) **Bessel mode.** With uniform eta and zero edge-current perturbation, J0(3.8317 r/a) decays at rate (eta/mu0)(3.8317/a)^2. The decay rate error was 9.7e-5, 2.4e-5 and 6.0e-6 at N = 100, 200, 400. That is second-order convergence and well under the 1% target.

(d) **Numerical convergence of the cycle.** Doubling the radial points to 1200 and halving the time step changed the base ramp time from 131.46 s to 131.40 s (0.04%).

## Observed results

**Module 2 crash (Figure 1).**

| Quantity | Value |
|---|---|
| r1 | 0.986 m |
| r_mix | 1.400 m |
| r_mix / r1 | 1.4196 |
| q0 after the crash | 1.000 |
| Highest q just inside r_mix after the crash | 1.075 |
| q just outside r_mix | 1.162 |
| Central Te | 20.0 keV to 14.65 keV |
| Fully flattened average inside r_mix | 14.77 keV |
| Current inside r_mix, distributed | 7.19 MA to 7.75 MA |
| Reverse current sheet at r_mix | -0.557 MA |

**Cycles (Figure 2, dq = 0.05).**

| Quantity | Value |
|---|---|
| First crash (relaxed start) | r1 = 0.768 m, r_mix = 1.099 m, Te0 20.0 to 16.64 keV |
| Later crashes | r1 = 0.705 to 0.714 m, r_mix = 0.958 to 0.969 m, Te0 20.0 to 17.08 to 17.15 keV |
| Ramp times | 143.3 s (first), then 130.5, 131.5, 131.6, 131.7, 131.8 s |
| Central Te after each drop | back to 90% of its pre-crash level in 0.25 s |
| Classic mu0 r1^2 / eta(0) at the triggers | 2000 to 2050 s (eta(0) = 3.1e-10 Ohm m at 20 keV) |
| Magnetic shear r q'/q at r1 at trigger | about 0.16 |

**Trigger depth sweep.** Ramp time is the mean over ramps after the first; shear is the mean over all triggered crashes.

| dq | Ramp time | Shear at r1 at trigger |
|---|---|---|
| 0.02 | 49.3 s | 0.095 |
| 0.05 | 131.4 s | 0.162 |
| 0.08 | 244.1 s | 0.202 |

**Heat diffusivity sweep.** With chi = 0.3 or 3 m^2/s, the ramp time changed by less than 0.3 s. The Te0 recovery time to 90% changed from 0.25 s to 0.81 s and 0.09 s.

## Interpretation

- **The mixing radius.** The Module 2 profile behaves almost like the parabolic test case: r_mix / r1 = 1.42, against sqrt(2) = 1.414. A full crash flattens the core out to 1.40 m of area radius, about 54% of a_eq. The post-crash q is not perfectly flat. It starts at exactly 1 on axis and rises to 1.075 at r_mix, then jumps to 1.16. That jump is the reverse current sheet the Kadomtsev model always leaves. A real plasma would smooth it out resistively.

- **Ramp time versus mu0 r1^2 / eta.** The ramp is about 8 to 40 times shorter than the classic resistive time, because q0 only has to move by dq, not relax all the way. If I assume q0 relaxes exponentially from 1 toward its steady value 0.875, the three ramp times give relaxation times of 283, 257 and 239 s. All three are close to tau_R/8, which fits one diffusion timescale with a geometric factor. This is a fit to my own runs, not an independent result.

- **The temperature trace.** It is a sharp drop followed by a very fast recovery and a long flat top, not the slow linear rise seen in experiments. That happens because I pinned the steady Te with a fixed source and an assumed chi. In a real plasma the core reheats over the whole period because the heating power and confinement set the rise. So the shape of my Te trace comes from the transport model, while the q0 trace comes from the physics of resistive diffusion. The ramp time barely depends on chi because Te recovers in under a second, long before q0 moves much.

- **Comparison with Porcelli et al. (1996), qualitative only.** Their model triggers the crash when the magnetic shear at q = 1 passes a critical value, and in ITER that value is raised by fast-particle (alpha) stabilization. In my runs, the shear at r1 at trigger rises steadily with dq (0.095, 0.162, 0.202). So a shear threshold acts like a q0 threshold here: a plasma that needs higher shear before crashing would show longer periods and bigger crashes, as the dq = 0.08 case does. I did not compute the potential-energy terms or the stabilization criteria from their paper, so I make no quantitative prediction.

## Limitations

- Cylinder, not torus. The Module 2 shape enters only through the area-mapped q profile, and the effective current is 8.53 MA instead of 15 MA. Toroidal effects on the m = 1 mode (which set when the crash happens in reality) are absent.
- Complete Kadomtsev reconnection is assumed. Many experiments see incomplete reconnection, with q0 staying below 1 after the crash, which this model cannot produce.
- Te is assumed: 20 keV center, 1 keV edge, shape chosen to match q0 = 0.875, with chi = 1 m^2/s, Z = 1 and lnLambda = 17. There is no neoclassical resistivity correction and no bootstrap or driven current. Neoclassical resistivity is higher off axis and would change the steady q profile and the ramp time.
- The trigger is a simple q0 threshold. dq is a free parameter, and the ramp times scale with it, so the 131 s base value is a model output for dq = 0.05, not a prediction for ITER.
- Density is uniform and fixed, and only electron temperature is mixed. The crash itself is instantaneous.

## Files

- `src/get_q.py`: Module 2 re-solve and area mapping
- `src/sawlib.py`: Kadomtsev map, resistive and heat solvers, Spitzer eta
- `src/validate.py`: tests (a) to (c)
- `src/run_cycles.py`: cycle runs
- `src/make_figs.py`: figures and results.json
- `out/fig1_kadomtsev_crash.png`, `out/fig2_sawtooth_trace.png`, `out/fig3_validation.png`, `out/results.json`, `out/validation.json`, `out/cycles_*.json`

## References

- Kadomtsev, B. B. (1975). Disruptive instability in tokamaks. Soviet Journal of Plasma Physics 1, 389.
- Porcelli, F., Boucher, D., and Rosenbluth, M. N. (1996). Model for the sawtooth period and amplitude. Plasma Physics and Controlled Fusion 38, 2163.
- Spitzer, L., and Harm, R. (1953). Transport phenomena in a completely ionized gas. Physical Review 89, 977.
- Huba, J. D. (2019). NRL Plasma Formulary. Naval Research Laboratory.
- von Goeler, S., Stodiek, W., and Sauthoff, N. (1974). Studies of internal disruptions and m = 1 oscillations in tokamak discharges with soft-X-ray techniques. Physical Review Letters 33, 1201.
