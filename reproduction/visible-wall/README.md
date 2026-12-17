# Gravity of an ordinary source on its own wall

The article’s same-wall equations concern a positive source and an observer on boundary 0. The long-wavelength Fourier coefficients of both metric potentials are −E/(2N k²). For the benchmark at common induced coupling 100, the script checks the short-wavelength coefficients relative to these limits. It uses the finite-stiffness limit and the analytic bounds on the background warp factor. It needs no saved numerical solution.

In a Python environment with python-flint 0.9.0 run `python -B visible-wall/check_limits.py` from the supplement root. The time-potential strength increases by about 2.986, the spatial-potential strength by about 1.034, and the short-wavelength spatial/time ratio is about 0.346303. These ratios describe asymptotic linear response. Obtaining a bound on physical interval length requires the response through the measured range and the measurement geometry.

## A check at two intermediate wavelengths

Let q denote physical spatial momentum times the interval length. In the flat comparator at the same induced coupling, the transfer entries are A = D = cosh(q), B = sinh(q)/q, and C = q sinh(q). With t = βq² the diagonal tensor Green function is (D + tB)/(C + t(A + D) + t²B). In the warped background the bulk derivative and mass coefficients are a⁴ and a². Both lie between 1 and exp(ε/3), and the endpoint tensor terms are the same in both forms. The ordering therefore also holds for each entire positive quadratic form, including its boundary terms. Inverting at q > 0 reverses the ordering. The warped diagonal response lies between exp(−ε/3) times the flat response and the flat response itself.

At q = 0.1 the normalized warped tensor response Nq²G_T,00 lies between 1.330 and 1.335. At q = 0.3 it lies between 1.815 and 1.822. The normalization uses the warped model's N at both points. The values establish appreciable variation of the tensor response within this momentum range. A laboratory force or a light-travel time requires the occupied-wall metric and the appropriate source and instrument response.
