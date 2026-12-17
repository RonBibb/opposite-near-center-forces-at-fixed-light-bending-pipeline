# Paper G stiff-wall onset on the common induced-coupling path

This certificate concerns the Paper G flat-slice background at fixed warp \(X=1.4107196860610394\) and \(\epsilon=0.01\), with \(\beta_0=\beta_1=\beta\in[10,100]\). The prescribed conserved positive point-worldline source is at rest on wall 1, and wall 0 receives its static first-order response. The near-center sign means the sign of \(F(0)=\lim_{R\downarrow0} a_R^{(1)}(R)/(ER)\), with positive sign outward, positive source energy \(E\), and \(R\) in interval units. The acceleration vanishes at the point \(R=0\) by symmetry. The observable and normalization are the ones used in the fixed-stiffness study.

## Result, 16 December 2026

The unique onset lies in **[41.2367, 41.3240]**. The strict sign-change bracket is \((41.20,41.35)\). At its two endpoints the outward-positive saturated coefficient lies in \([-7.81660,-2.34839]\times10^{-8}\) and \([1.66013,7.11310]\times10^{-8}\), respectively. All 90 closed unit coupling boxes enclose a strictly positive derivative. The global lower bound exceeds \(3.9472\times10^{-8}\). The two independent ODE meshes estimate the crossing at \(41.28031750\). The [interval receipt](certified.json) contains the full force and derivative enclosures, and the [exact-rational verifier output](summary.json) records the contracted bracket.

## Why the saturated coefficient decides the finite-stiffness question

Write \(n_i=1-c_i\beta\) and \(s=n_0n_1\), where

\[
 c_0=\frac{\epsilon(2X-1+e^{-2X})}{6},\qquad
 c_1=\frac{\epsilon[1-(2X+1)e^{-2X}]}{6}.
\]

Both \(c_i\) and both \(n_i\) are positive throughout the scan. The original tensor endpoint load is \(\beta k^2\) at each wall. The original scalar endpoint loads are \(L_i=\kappa_i+2w_i k^2/D_i\), with \(\kappa_i=2\beta/(3n_i)\), \(w_0=1/(X^2\epsilon)\), and \(w_1=w_0e^{2X}\). If \((a,b,c,d)\) are the row-major entries of a sector's bulk fundamental matrix, the opposite-wall response is \(1/H\) with \(H=c+dL_0+aL_1+bL_0L_1\).

For each \(k>0\), all transfer entries are positive, so the scalar response increases strictly with each stiffness. Setting both reciprocal stiffnesses to zero gives the pointwise supremum. The low- and high-momentum envelopes below also bound the scalar integrand uniformly for all positive finite \(D_i\), so dominated convergence gives the double-infinite limit of the central scalar moment. The central Fourier weight is exactly one and the tensor sector is independent of stiffness. Therefore \(F(0)\) for every finite pair is strictly below the saturated value \(F_\infty(0)\). Conversely, if \(F_\infty(0)>0\), arbitrarily large finite positive pairs bring the coefficient as close to it as desired, so some pair has \(F(0)>0\). Such a pair may also be chosen with \(D_0>2X\) and \(D_1>0\), which gives positive bare curvatures on both walls in this model.

It follows that on the lower side of the unique saturated zero, every finite positive stiffness pair is inward sufficiently near the center. This also holds at the zero itself. Above the zero, an outward near-center force exists for some finite positive pair at every scanned \(\beta\). The zero gives the infimum of the allowed couplings. The central coefficient threshold for the particular pair \(D_0=D_1=3\) is separately enclosed in \([91.066,91.232]\) in the [fixed-stiffness study](../coupling-thresholds/README.md).

## Numerical enclosure

At zero reciprocal stiffness the normalizations can be multiplied into the scalar denominator. Setting \(u=2\beta/3\), define

\[
 K_S=sH_S=c_S n_0n_1+d_S u n_1+a_S u n_0+b_Su^2,
 \qquad H_T=c_T+\beta k^2(a_T+d_T)+b_T\beta^2k^4.
\]

The coefficient is

\[
 F_\infty(0)=\frac{1}{54\pi^2}\int_0^\infty
     \left(\frac{k^2}{K_S}-\frac{6k^4}{H_T}\right)\,dk.
\]

The transfer matrices are independent of \(\beta\) at fixed warp. The derivative uses \(6k^4 H_T'/H_T^2-k^2 K_S'/K_S^2\), where \(H_T'=k^2(a_T+d_T+2\beta k^2b_T)\). The code differentiates the quadratic \(K_S\) in \(\beta\) directly. The coefficients of \(\beta\) and \(\beta^2\) in that quadratic are

\[
 \frac{2(a_S+d_S)}{3}-(c_0+c_1)c_S,
 \qquad
 \frac{4b_S}{9}+c_0c_1c_S-\frac{2(c_0 a_S+c_1 d_S)}{3}.
\]

On each bulk cell, bounds on the cooperative first-order system matrices give componentwise lower and upper transfer products. Their positive entries increase with \(k^2\). For the point forces, positivity gives decreasing resolvents in \(k\), so the outer transfer bounds at either end of each momentum panel bracket the integral when multiplied by the exact monomial panel weights. For the derivatives, on each momentum panel the lower transfer at the left edge and the upper transfer at the right edge enclose every matrix entry throughout that panel. The differentiated rational expressions are then enclosed by Arb on the product of a momentum panel and a closed coupling box, and integrated with the exact same polynomial weights. Point forces use 4,096 bulk cells and 22,769 momentum nodes. The derivative cover uses 256 bulk cells and 2,847 momentum nodes. Both use 120-bit Arb arithmetic.

The first and last momentum nodes are \(0.005\) and \(160\). In the infrared, the unit-load tensor response obeys \(G_T\le 1/(2\beta k^2)\) and the scalar obeys \(R_S\le1/(\kappa_0+\kappa_1)\), before multiplication by \(1/s\). The inequalities follow from \(a,d\ge1\) and nonnegative off-diagonal entries. In the ultraviolet, the inherited positive constant bulk comparison gives \(H(k)\ge g k\sinh(k\sqrt{fg})/\sqrt{fg}\) for either channel, from global lower bounds \(f\) on the upper off-diagonal coefficient and \(g k^2\) on the lower one. This gives integrable, explicitly evaluated exponential envelopes even when both scalar spectral endpoint loads vanish.

For both tails of the derivative, \(0\le H'/H\le L'_0/L_0+L'_1/L_1\) follows by positivity of the denominator polynomial in the loads. This gives the relative tensor derivative bound \(2/\beta\). Since \(\kappa'_i/\kappa_i=1/(\beta n_i)\), the corresponding relative scalar derivative bound for \(1/(sH_S)\) is

\[
 \frac{c_0}{n_0}+\frac{c_1}{n_1}+\frac{1/n_0+1/n_1}{\beta}.
\]

The bounds are integrable uniformly on the compact coupling interval and justify differentiation under the integral. The certificate reports the force and derivative intervals rounded outward. The verifier checks continuity of the derivative-box cover and strict signs. It contracts the signed bracket by intersecting mean-value bounds with exact rational arithmetic.

## Reproduction

The reference environment was Python 3.14.4, python-flint 0.9.0 and FLINT 3.6.0. From a clean copy of this directory:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install python-flint==0.9.0
shasum -a 256 -c SHA256SUMS
python -B certify_onset.py --workers 6 --output replay.json
python -B verify_onset.py certified.json --replay replay.json --diagnostic diagnostic.json
```

All certificate inputs are local to this directory. The inherited transfer source is byte-identical to the copy used in the [equal-coupling study](../coupling-thresholds/README.md) and the [beta=10 stiffness study](../beta10/README.md), SHA-256 `c8bf7d1f13ac89120d04c0aeec8506cf4ab44ec8de4116192383d3692166a17a`. The model and force conventions are described in the accompanying Paper G article. This package uses the unchanged original bulk comparison and the two zero reciprocal-stiffness scalar loads. The calculation treats only the central static linear observable at the specified warp on the common-coupling path.

The optional independent floating-point check uses DOP853 for both original bulk systems and Simpson quadrature at two mesh sizes. Its inputs are the same published-form model coefficients, and its ODE implementation uses neither the validated transfer matrices nor the interval quadrature. The numerical root and midpoint derivatives are diagnostics. The strict signs, whole-domain monotonicity and root enclosure use Arb.

```sh
python -m pip install numpy==2.4.4 scipy==1.17.1
OPENBLAS_NUM_THREADS=1 python -B diagnostic.py > diagnostic-replay.json
python -B verify_onset.py certified.json --diagnostic diagnostic-replay.json
```
