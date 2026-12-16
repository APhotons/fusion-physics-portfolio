# Fusion Physics Portfolio

I’m **Manav Thompson**, an Easton Area High School student taking physics at Lafayette College. I put this portfolio together to explore plasma physics and magnetic-confinement fusion through computational models.

My studies cover tokamak equilibrium, charged-particle motion, electrostatic instabilities, and fusion transport. I compare the models with analytic results and record where they agree, where they break down, and what I would test next. Each study includes source code, saved results, and a write-up of its methods and limitations.

**Interactive version:** [site/index.html](site/index.html) has a project gallery and two live simulations, a Lawson-criterion calculator and a tokamak orbit launcher. With GitHub Pages turned on for this repository, it opens at https://aphotons.github.io/fusion-physics-portfolio/site/.

## Start with these studies

| Study | Question | Reference result from the saved study | Explore |
| --- | --- | --- | --- |
| Fixed-boundary equilibrium | Does the Grad-Shafranov solver converge to an analytic equilibrium? | Fitted grid-convergence order **2.02** against a Solov'ev solution | [Report](m2/writeup.md), [code](m2/gs_solver.py), [results](m2/results.json) |
| Magnetized plasma instability | When do full particle orbits agree with guiding-center dynamics? | Refined-grid guiding-center diocotron growth rates within **0.6%** of linear theory for modes **3 through 6** | [Report](m6/writeup.md), [follow-up](m6/writeup_addendum.md), [code](m6/pic2d.py) |
| Tokamak design | Can a simple coil model satisfy a set of equilibrium and stability targets? | ITER-target and negative-triangularity teaching designs each met the exercise's **nine design goals** | [Report](m1/writeup.md), [configurations](m1/configs), [code](m1/scripts/byot.py) |
| Kinetic plasma waves | How do particle noise, beam temperature, and discretization affect measured growth and damping? | Comparisons with cold-beam and kinetic dispersion relations, with follow-up fits | [Report](m4/writeup.md), [theory](m4/dispersion.py), [code](m4/pic1d.py) |

The values above describe the configurations in the saved reports. The fast checks below test selected analytic limits and conservation properties; they do not rerun every study or certify every reported number.

### Equilibrium convergence

![Grid convergence against the analytic Solov'ev solution](m2/convergence.png)

### Diocotron growth rates

![Diocotron growth-rate comparisons with linear theory](m6/diocotron_growth_rate_vs_k.png)

## Run the fast checks

Use Python 3.12 or newer. From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`. TokaMaker studies use Linux or WSL; the core NumPy/SciPy checks run without TokaMaker or a GPU.

The checks cover equilibrium grid convergence, two-stream growth, Landau roots, PIC charge conservation, and Boris energy conservation. See [validation notes](docs/VALIDATION.md) for what was checked during repository preparation.

## Reproduce a study

Run a study in a separate output copy to preserve the saved reference figures and results:

```bash
python scripts/run_study.py equilibrium --quick
python scripts/run_study.py pic1d --quick --only validation
python scripts/run_study.py pic2d --quick --only val
python scripts/run_study.py orbits gyration
```

Each command prints the output directory under `.check-runs/`. Full-resolution studies can take minutes or longer and may use considerably more memory than the fast checks. The per-study READMEs describe their options. For the coil-design exercise, install `requirements-optional.txt` and follow [the TokaMaker instructions](m1/README.md).

## Other studies

The repository also preserves extensions on shaped-field orbits, bootstrap current, alpha-particle losses, collisions, transport, MHD stability, tearing modes, neutral-beam injection, and sawtooth cycles. These retain their original module numbering and saved outputs. [The module guide](docs/MODULES.md) lists their reports, dependencies, and entry points.

Start with the featured studies above. The extended calculations are exploratory models, and their reports describe unresolved numerical and physical limitations.

## About this project

My interests are plasma physics, fusion, and scientific computing. I directed the study questions and design choices, with AI coding assistance for implementation and visualization.

The TokaMaker exercise follows Columbia University's published **Build Your Own Tokamak** materials and uses the **Open FUSION Toolkit**. It is an independent educational project. Original third-party course materials are linked rather than copied into this repository. Scientific references and software acknowledgments are collected in [REFERENCES.md](REFERENCES.md); detailed references remain in the individual reports.
