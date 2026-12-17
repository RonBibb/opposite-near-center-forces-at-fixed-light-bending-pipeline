# Numerical diagnostics

Use Python 3 with NumPy, SciPy and Matplotlib. From the benchmark directory, the following commands reproduce the tables and figures.

```sh
python3 -B crosscheck/crosscheck.py --curves crosscheck/curves.csv > crosscheck/crosscheck.json
python3 -B crosscheck/scales.py > crosscheck/scales.json
python3 -B figure/plot_observables.py certified.json
python3 -B figure/plot_stiffness.py
```

The first script integrates the tensor and scalar equations with DOP853 on two momentum grids. Simpson quadrature supplies the smooth curves. The light angle per energy is the integral of k² G_T(k) J₁(kb) dk/(2π). The second script computes the scalar masses by finite elements and shooting, the force ratios against the Newtonian asymptote, and the central-force transition curve by quadrature and root finding on two grids. Figures are written in figure/. For rigorous finite-radius force signs and the first crossing, use the verifier in the archive root.

The separate script `python3 -B crosscheck/lensing_mass.py` computes the effective spherical lensing mass at R = 2. It differentiates the three-dimensional tensor potential and uses the same mass unit as the dynamical masses. Two momentum grids give M_lens(2)/E = 0.03000656233. This is a floating-point diagnostic.
