# Installing TokaMaker (Open FUSION Toolkit)

Every step below was run and worked in a Linux cloud container (Ubuntu 24.04.5, x86_64, Python 3.13.18, glibc 2.39) on 2026-12-12. The same steps should work on Windows 11 with WSL2 Ubuntu (22.04 or 24.04).

## The short version

OFT is now published on PyPI as a prebuilt Linux wheel, so there is no tarball to unpack and no OFT_ROOTPATH or PYTHONPATH to set.

```bash
pip install OpenFUSIONToolkit==26.9 triangle
python3 -c "from OpenFUSIONToolkit.TokaMaker import TokaMaker; print('ok')"
```

## What I tried, in order

1. GitHub release tarball (the method in the Colab notebook, `OpenFUSIONToolkit_v1.0.0-beta6-Ubuntu_22_04-GNU-x86_64.tar.gz`). Blocked in this container: `github.com` returned HTTP 403 from the network proxy for this repository. I did not retry. On your own machine this route still works, but you do not need it.
2. PyPI. `pip index versions OpenFUSIONToolkit` showed versions 26.9 and 26.6. The wheel is `openfusiontoolkit-26.9-py3-none-manylinux_2_28_x86_64.whl` (20 MB). It bundles liboft.so, liboftpy.so, HDF5, libgfortran and libgomp, so no compiler is needed.
3. Installed it:
   ```bash
   pip install --break-system-packages OpenFUSIONToolkit==26.9
   ```
   This pulled in h5py 3.16.0, netCDF4 1.7.5.1, cftime 1.6.6.1 (numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2 were already present).
4. Installed the mesh generator used by `gs_Domain.build_mesh()`:
   ```bash
   pip install --break-system-packages triangle
   ```
5. Smoke test: ran the Columbia Colab template with its default values as a plain script (`scripts/smoke_template.py`). It meshed (3090 points, 6046 cells), solved in 14 nonlinear iterations (0.17 s), printed equilibrium statistics, and ran the vertical stability eigenvalue calls. Whole run: about 4 s.

## Steps for Manav's Windows + WSL Ubuntu machine

Open the Ubuntu (WSL) terminal, not PowerShell.

```bash
# 1. System packages (only needed once)
sudo apt update
sudo apt install -y python3 python3-pip python3-venv

# 2. A virtual environment keeps OFT separate from system Python
python3 -m venv ~/oft-venv
source ~/oft-venv/bin/activate        # run this every time you open a new terminal

# 3. Install TokaMaker and its helpers
pip install --upgrade pip
pip install OpenFUSIONToolkit==26.9 triangle jupyter

# 4. Check it imports
python -c "from OpenFUSIONToolkit.TokaMaker import TokaMaker; from OpenFUSIONToolkit import OFT_env; print('TokaMaker ok')"

# 5. Run this module's scripts (copy the m1 folder into WSL first, e.g. ~/fusion/m1)
cd ~/fusion/m1
python -u scripts/smoke_template.py runs/smoke.png
```

Inside a venv you do not need `--break-system-packages`. Without a venv on Ubuntu 24.04, pip refuses to install system-wide unless you add that flag.

Requirements: x86_64 Linux with glibc 2.28 or newer (Ubuntu 20.04 and later are fine). The wheel is `py3-none`, so any Python 3 version that has numpy, scipy and matplotlib wheels works.

## Things that differ from the Colab notebook (v1.0.0-beta6 vs v26.9)

- `tokamaker.solve()` now returns an equilibrium object, not an error flag. A failed solve raises an exception instead of returning a nonzero flag.
- `set_isoflux()`, `eig_td()` and `eig_wall()` still work but print DeprecationWarnings. New names: `set_isoflux_constraints()`, `compute_linear_stability()`, `compute_wall_modes()`.
- The Fortran solver prints straight to the terminal, so run Python with `-u` (unbuffered) if you want the Python prints and the solver output in the right order.
- Only one TokaMaker object per Python process is safe. To change the mesh, call `tokamaker.reset()` or start a new process (the scripts here start a new process for each case).

## If you want the GitHub examples

The official examples (including the ITER ones) live at
https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit/tree/main/src/examples/TokaMaker
On your own machine you can simply `git clone https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit.git` and open `src/examples/TokaMaker/ITER/`.
