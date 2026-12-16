# References and software

The individual reports contain the references used for each calculation. Main starting points:

- [Columbia Fusion Research Center: Build Your Own Tokamak](https://fusion.columbia.edu/build-your-own-tokamak), the teaching exercise used in `m1`.
- [Open FUSION Toolkit / TokaMaker](https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit), the free-boundary equilibrium software used in `m1` and the source of the ITER example geometry in `m1/iter_ref/ITER_geom.json`. The upstream repository retains its own license and attribution requirements.
- Cerfon and Freidberg (2010), *One size fits all analytic solutions to the Grad-Shafranov equation*, Physics of Plasmas 17, 032502, used for the equilibrium benchmark in `m2`.
- [NumPy](https://numpy.org/), [SciPy](https://scipy.org/), and [Matplotlib](https://matplotlib.org/), used by the core studies.
- [Numba](https://numba.pydata.org/), used by optional compiled particle kernels.

Software dependencies are installed separately. No blanket license is added for the project's code in this initial release; third-party materials retain their existing terms.
