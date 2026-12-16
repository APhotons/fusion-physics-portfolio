# Module guide

Original module names are kept so cross-study references remain traceable. The core fast checks do not rerun the extended studies.

| Folder | Study | Report | Source entry points | Dependencies / status |
| --- | --- | --- | --- | --- |
| [m1](../m1) | TokaMaker coil-design exercise | [Report](../m1/writeup.md) | [scripts/byot.py](../m1/scripts/byot.py) | OpenFUSIONToolkit and Triangle |
| [m2](../m2) | Fixed-boundary equilibrium | [Report](../m2/writeup.md) | [run_all.py](../m2/run_all.py) | Core requirements |
| [m3](../m3) | Circular-tokamak particle orbits | [Report](../m3/writeup.md) | [run_all.py](../m3/run_all.py) | Core requirements |
| [m3shaped](../m3shaped) | Orbits in shaped equilibria | [Report](../m3shaped/out/writeup.md) | [src/gen_eq.py](../m3shaped/src/gen_eq.py), [src/run_orbits.py](../m3shaped/src/run_orbits.py) | Core requirements; saved equilibria included |
| [m4](../m4) | 1D PIC and kinetic dispersion | [Report](../m4/writeup.md) | [run_all.py](../m4/run_all.py) | Core requirements |
| [m4fix](../m4fix) | Follow-up fits for 1D PIC | [Report](../m4fix/writeup.md) | [refit.py](../m4fix/refit.py), [refit_k02.py](../m4fix/refit_k02.py) | m4 raw histories must be regenerated |
| [m4ia](../m4ia) | Ion-acoustic PIC and Vlasov comparisons | [Report](../m4ia/writeup.md) | [ia_final.py](../m4ia/ia_final.py) | Core requirements |
| [m6](../m6) | 2D PIC and diocotron instability | [Report](../m6/writeup.md) | [run_all.py](../m6/run_all.py), [addendum.py](../m6/addendum.py) | Core requirements |
| [m8work](../m8work) | Bootstrap current and pedestal extension | [Report](../m8work/out/writeup.md) | [m2/gs_solver.py](../m8work/m2/gs_solver.py), [m2/run_all.py](../m8work/m2/run_all.py) | Core requirements; see source usage |
| [m9q](../m9q) | Shaped-orbit comparison at matched q | [Report](../m9q/out/writeup.md) | [src/analyze_q95.py](../m9q/src/analyze_q95.py), [src/bootstrap.py](../m9q/src/bootstrap.py) | Core requirements |
| [m9c](../m9c) | Shaped-orbit comparison at matched current profile | [Report](../m9c/out/writeup_v2.md) | [src/analyze_local_q.py](../m9c/src/analyze_local_q.py), [src/analyze_q95.py](../m9c/src/analyze_q95.py) | Core requirements |
| [m10](../m10) | Fusion alpha losses and toroidal-field ripple | [Report](../m10/writeup_ripple.md) | [src/alphas.py](../m10/src/alphas.py), [src/ripple.py](../m10/src/ripple.py) | Numba for compiled kernels; saved field exports included |
| [m11](../m11) | Neoclassical particle and heat transport | [Report](../m11/writeup.md) | [src/scan.py](../m11/src/scan.py), [src/scan_heat.py](../m11/src/scan_heat.py) | Core requirements |
| [m12](../m12) | Radial transport and power balance | [Report](../m12/writeup.md) | [src/validate.py](../m12/src/validate.py), [src/run_all.py](../m12/src/run_all.py) | Core requirements; m10 saved TokaMaker field export |
| [m13](../m13) | Local MHD stability | [Report](../m13/writeup.md) | [src/validate.py](../m13/src/validate.py) | Core requirements; shaped equilibria from m3shaped |
| [m14](../m14) | Tearing modes and magnetic islands | [Report](../m14/writeup.md) | [src/m2profile.py](../m14/src/m2profile.py), [src/make_figs.py](../m14/src/make_figs.py) | Core requirements; see source usage |
| [m15](../m15) | Neutral-beam injection extension | No consolidated report in the saved snapshot | [src/validate.py](../m15/src/validate.py) | Exploratory snapshot; inspect source and saved outputs |
| [m16](../m16) | Sawtooth relaxation cycles | [Report](../m16/writeup.md) | [src/validate.py](../m16/src/validate.py) | Core requirements; see source usage |
