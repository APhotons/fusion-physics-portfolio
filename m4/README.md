# Module 4: 1D electrostatic PIC code and kinetic plasma studies

A small, vectorized particle-in-cell (PIC) code for a 1D periodic electron
plasma with a fixed ion background, plus the kinetic theory needed to check
it. It reproduces the cold two-stream growth rate, measures Landau damping
against the exact roots of the kinetic dispersion relation, follows the
warm two-stream instability until it shuts off, and compares quiet-start and
random particle loading.

## Files

| File | What it is |
|---|---|
| `pic1d.py` | PIC library: CIC deposit and gather, FFT Poisson solve (optional CIC shape-function correction), leapfrog push, energy and Fourier-mode diagnostics, quiet and random loaders, fit helpers |
| `dispersion.py` | Plasma dispersion function Z via `scipy.special.wofz`, Landau roots, cold and warm two-stream growth rates, Penrose threshold |
| `run_all.py` | Runs every study, caches raw data in `data/`, writes figures, `results.json` and `phase_space_for_web.json` |
| `writeup.md` | Question, method, validation, results, interpretation, limitations, next steps |
| `results.json` | Every number quoted in the writeup |
| `*.png` | Figures, light theme (white background). `dark/*.png` holds the same figures on a dark background |
| `phase_space_for_web.json` | 40 frames x 2000 particles of the two-stream run, for an interactive animation |

## Units

`omega_p = 1` (total electron plasma frequency), `eps0 = 1`, electron
`q/m = -1`, ions fixed. Maxwellian runs use `vth = 1`, so lengths are in
Debye lengths. Beam runs use `v0 = 1`, so lengths are in `v0/omega_p`.

## Running

From the repository root, follow the shared [environment setup](../README.md#run-the-fast-checks), then run:

```bash
python scripts/run_study.py pic1d --quick --only validation
```

The wrapper copies this study to `.check-runs/` before running it, preserving the stored reference outputs. For a full run, omit `--quick`; inspect `run_all.py` for study selection options.

## Optional GPU run with CuPy (RTX 4080)

All array math in `pic1d.py` goes through the module name `xp`. To put the
particles and FFTs on the GPU:

```bash
pip install cupy-cuda12x          # needs the NVIDIA driver with WSL CUDA support
PIC_BACKEND=cupy python run_all.py --force
```

Loading and analysis stay on the CPU (NumPy); the arrays move to the GPU once
per run and the diagnostics copy one small scalar per step back. CuPy has
`bincount` with weights, `floor`, fancy indexing and `rfft/irfft`, which is
everything the inner loop uses. The per-step Python loop and the scalar
transfers mean the GPU pays off mainly above about 10^6 particles; try
10^7 particles on the 4080 (16 GB holds roughly 10^8 doubles of particle
data). This path has not been tested here (no GPU in the build environment),
so check the cold two-stream validation number first after switching.

## What each study checks

- **Validation A (cold two-stream)**: growth rate of `|E_k|` at
  `k v0 = sqrt(3/8) omega_p` vs `gamma_max = omega_p/(2 sqrt 2)`, plus a scan
  over k against the full cold-beam dispersion relation.
- **Study 1 (Landau damping)**: damping rate and frequency for
  `k lambda_D = 0.3, 0.4, 0.5, 0.6` vs the roots of
  `1 + [1 + zeta Z(zeta)]/(k lambda_D)^2 = 0`, plus a large-amplitude run
  (`alpha = 0.5`) showing particle trapping.
- **Study 2 (warm two-stream)**: growth rate vs beam spread `vt/v0` against
  the kinetic dispersion relation for two drifting Maxwellians.
- **Study 3 (noise)**: field-energy noise floor vs particle number for
  random and quiet loading, and how cleanly each resolves a linear phase.
