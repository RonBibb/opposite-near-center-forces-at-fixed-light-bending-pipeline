# Diagonal sign used in the source-stiffness theorem

At common induced coefficient 100 and equal stiffness D = 2.440, the outward central acceleration coefficient satisfies 0.2833 ≤ 10⁸ C ≤ 3.063. The negative endpoint at D = 2.405 satisfies −2.979 ≤ 10⁸ C ≤ −0.2227. Section 5 proves strict monotonicity analytically. Since 2.440 < 2X, the positive diagonal sign supplies the positive end for every receiving stiffness in the locally convex range. The vanishing-stiffness limit supplies the negative end. Uniqueness follows from strict monotonicity in source stiffness.

From the supplement root, verify the two printed inequalities with Python 3.

```sh
python3 -B central-stiffness/verify.py
```

The verifier uses exact rational arithmetic on the archived outward-rounded scalar and tensor moments, the positive normalization s, and rational bounds for π. It checks C = (I_S/s − 6 I_T)/(54 π²) against the printed inequalities and compares the saved acceleration bounds with the same inequalities.

To regenerate the transfer enclosures from the equations, use a Python environment with python-flint 0.9.0 (the archived run used FLINT 3.6.0), then run the following from the supplement root. Supply an unused output filename outside the extraction directory.

```sh
sh central-stiffness/recompute.sh ../central-replay.json
```

The computation uses 1,024 bulk cells, 8,539 momentum nodes, 120-bit arithmetic and two workers. It verifies the D = 100 control against the included data/central_refined.json and compares every scientific field with data/certified_linux.json. Platform, timing, worker and historical source-path metadata are excluded from the replay equality test.

The signed bounds are in the unmodified numerical record from public pipeline v1.0.0. Its historical input_SHA256 entries include relative paths from the original production checkout. Those strings record provenance. The regeneration code reads only the included control file and its own source. The supplied generator follows the tagged public implementation, with a portable processor-affinity metadata field and an updated documentation pointer. SHA256SUMS identifies the exact distributed bytes.
