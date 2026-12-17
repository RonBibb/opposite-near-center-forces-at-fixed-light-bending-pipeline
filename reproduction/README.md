# Supplement to *Reversing the near-center force at fixed light bending in a stabilized braneworld*

Preprint and supplement DOI: [10.5281/zenodo.25334032](https://doi.org/10.5281/zenodo.25334032).

The cross-boundary calculations use the same prescribed positive point source. The reference warp has ε = 0.01. A separate finite-radius calculation doubles ε at fixed X. The stiffness comparisons hold the induced coefficients fixed. Varying the common induced gravity coupling also changes the tensor response. One coupling test holds both stiffnesses at 3. A second takes both stiffnesses to infinity to determine when any finite positive pair can produce an outward near-center force.

| Directory | Result | Evidence |
|---|---|---|
| [central-stiffness](central-stiffness/README.md) | The diagonal coefficient is strictly positive at D = 2.440 and strictly negative at D = 2.405 for β = 100. | Archived transfer moments, exact-rational sign check and regeneration code for the computer-assisted part of Section 5 |
| [benchmark](benchmark/README.md) | At β = 100 and receiving stiffness 3, the soft and stiff examples have opposite accelerations through 4.375493 interval lengths. | Radius-slab certificates, replay, and sources for the two cross-boundary figures |
| [second-warp](second-warp/README.md) | At ε = 0.02 and R = 4, the original soft/stiff pair gives inward/outward accelerations with identical light bending within this pair. | Interval calculation, rational verification and an independent shooting calculation |
| [beta10](beta10/README.md) | At β = 10 all positive stiffness pairs give an inward near-center acceleration. Both examples are inward at R = 4. | The refined.json scalar saturation upper bound divided by the tensor lower bound is less than 0.077. The two finite-radius signs are enclosed separately. |
| [coupling-thresholds](coupling-thresholds/README.md) | At both stiffnesses equal to 3, the unique central and R = 4 zeros on 10 ≤ β ≤ 100 fall in [91.066, 91.232] and [96.326, 96.632]. | Force signs, derivatives on 90 closed coupling intervals, and exact rational contraction |
| [stiff-wall-onset](stiff-wall-onset/README.md) | On the original warp and on 10 ≤ β ≤ 100, the unique onset for any finite positive stiffness pair lies in [41.2367, 41.3240]. At the onset every finite pair is still inward. | Signed force enclosures, positive derivatives on all 90 closed coupling intervals, exact-rational root contraction, and an independent numerical cross-check |
| [visible-wall](visible-wall/README.md) | Short- and long-wavelength responses for a source and probe on the same wall, including the time-potential ratio and gravitational slip | Direct interval-arithmetic check of the limiting formulas |
| [same-wall-force](same-wall-force/README.md) | At fixed dimensionless warp and couplings the visible-wall force falls from 2.986 times the long-distance Newtonian value to unity. The softer distant wall strengthens the attraction at every finite separation. | Analytic decomposition, mode data, numerical refinements, light-mode certificates and force figure |
| [same-wall-force/experiment](same-wall-force/experiment/README.md) | The reduced torque fit reaches its first diagnostic profile crossings near 4.3 and 5.2 micrometres. Both science and calibration return to a common rescaling at large interval length. | Measured inputs from the cited public sources, Fourier–Bessel geometry, torque templates, profile calculations and controls |
| [Gap and calibration records](same-wall-force/experiment/gap-records/README.md) | Run tables, display coordinates and calibration assumptions used to check the sensitivity of the reconstruction. | Three figure readings, eight direct science/centering joins, inferred display memberships and a verifier that works from the supplied CSVs |

[Supporting derivations (PDF)](supporting-derivations.pdf) · [Editable TeX](supporting-derivations.tex). Sections S1–S4 give the high-stiffness bound, optical estimate, circular-probe benchmark and sufficient orbit radii.

The following commands check the supplied records after extraction. The linked directory instructions also give the commands and software versions for recomputing the interval bounds from the transfer equations.

```sh
python3 -B same-wall-force/experiment/gap-records/verify.py
python3 -B second-warp/verify.py
python3 -B central-stiffness/verify.py
(cd stiff-wall-onset && python3 -B verify_onset.py certified.json --diagnostic diagnostic.json | cmp - summary.json)
(cd benchmark && python3 -B verify.py certified.json --replay replay.json)
(cd beta10 && python3 -B verify_beta10.py certified.json --replay replay.json && python3 -B verify_beta10.py refined.json)
(cd coupling-thresholds && python3 -B verify_beta_brackets.py refined.json && python3 -B combine.py derivative_bounds.json certified.json refined.json | cmp - contracted.json)
```

With python-flint 0.9.0 installed, run `python -B visible-wall/check_limits.py` to check the occupied-wall coefficients.

An additional shooting calculation transforms the dependent variables, matches the two endpoint solutions at the midpoint, and uses Gauss–Legendre quadrature. Run `python3 -B independent_shooting.py` from the supplement root with NumPy and SciPy. It compares the two numerical zeros, the β = 10 forces, and sampled derivatives with the certified intervals. The rigorous uniqueness statements use the complete interval enclosures.

The new same-wall force and experimental sections have their own reproduction instructions. The quick checks use saved evidence. For the exact interval integration and a reconstruction of the torque kernels, follow the separate regeneration steps in the linked documents. The force and torque outputs use distinct error models.

The frozen transfer modules retain their original checksums. Their historical docstrings refer to RESULT.md. The reproduction instructions are now in each calculation directory’s README. Source-path strings in historical receipts identify archived inputs. All current replay commands read from this package.

SHA256SUMS records the contents of this supplement.
