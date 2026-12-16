# Module 3: Charged-particle orbits in a tokamak

Full-orbit (Boris) and guiding-center (RK4) pushers for ions in a model tokamak field, with validation against analytic gyration, drifts and conservation laws, passing vs banana orbits, and the trapped fraction against inverse aspect ratio. See `writeup.md` for the question, numbers and interpretation.

## Files

| File | What it is |
|---|---|
| `orbits.py` | Field model (toroidal 1/R field plus poloidal field from a q profile, circular surfaces), Boris full-orbit pusher, guiding-center pusher, invariants, bounce and width analysis, trapped/passing classifier |
| `run_all.py` | Runs every study, writes the PNG figures, `results.json` and `orbits_for_web.json` |
| `results.json` | Every number quoted in the writeup |
| `orbits_for_web.json` | Sample orbits for the interactive explorer on the portfolio page |
| `gyration_validation.png` | Gyration, step-size convergence, Boris vs RK4 energy, drift speed vs theory |
| `passing_vs_banana.png` | Poloidal view of passing and trapped orbits, one banana, width vs energy |
| `orbit_3d.png` | 3D full-orbit paths and top view |
| `conservation.png` | Energy, magnetic moment and P_phi over ten bounces; step-size dependence |
| `trapped_fraction.png` | Trapped fraction vs epsilon; measured trapping boundary for co and counter ions |
| `writeup.md` | Writeup |

## Running

Needs Python 3.10 or newer with numpy and matplotlib.

```bash
pip install numpy matplotlib
python run_all.py                 # everything, about 10 to 15 minutes on one core
python run_all.py gyration        # one or more sections: gyration orbits trapped benchmark
python run_all.py trapped --quick # fewer particles, quick smoke test
```

Sections merge their numbers into `results.json`, so they can run separately. The `benchmark` section reads `_dev/orbit_cache.npz`, written by the `orbits` section, so run `orbits` first.

On Windows, the same commands work in WSL Ubuntu or in native Python (`py -3.12 run_all.py`).

## Units

SI throughout. Energies are quoted in keV, times in microseconds, lengths in metres or centimetres. Representative device: R0 = 1.7 m, a = 0.5 m, B0 = 2 T, q(r) = 1 + 3 (r/a)^2.
