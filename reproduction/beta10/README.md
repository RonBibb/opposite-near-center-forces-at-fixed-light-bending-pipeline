# Paper G — force certificate at $\beta_0=\beta_1=10$

**At the original warp, both specified stiffness examples accelerate inward at $R=4$. The near-center acceleration is inward for every pair of positive scalar boundary stiffnesses.** This holds at the submitted model's warp parameters $X=1.4107196860610394$ and $\epsilon=0.01$, after setting both induced Einstein coefficients to 10. The source is the same prescribed conserved positive point worldline at rest on boundary 1 with empty receiver 0. The background is still a solution because each induced background Einstein tensor vanishes on the flat slices. All results concern the static first-order response in interval units.

## Signed bounds

Write $F(R)=a_R^{(1)}(R)/(ER)$ with outward-positive sign, and use its continuous limit for $F(0)$. The acceleration vanishes at the center by symmetry. These are outward-rounded intervals from [certified.json](certified.json).

| Receiving and source stiffnesses | $10^4 F(0)$ | $10^5 F(4)$ |
|---|---:|---:|
| $D_0=3, D_1=1/12$ | $[-2.027021,-2.004140]$ | $[-2.043234,-2.006873]$ |
| $D_0=3, D_1=3$ | $[-1.996733,-1.973182]$ | $[-1.963304,-1.925576]$ |
| $D_0=D_1=2.440$ | $[-2.002203,-1.978782]$ | |
| $D_0=3, D_1\to\infty$ | $[-1.932061,-1.906528]$ | |
| $D_0,D_1\to\infty$ | $[-1.877750,-1.850322]$ | |

The examples have strictly positive bare curvatures $U_0''=D_0-2X$, $U_1''=D_1+2X$. At $R=0$ the central tensor target $6s I_{\rm T}$ lies in $[0.102204,0.103369]$. The diagonal scalar moment at 2.440 lies in $[0.00133593,0.00136490]$. Over independent stiffnesses, the supremum of the scalar moment lies in the saturation interval $[0.00767811,0.00791130]$. For both examples the full first-order light-bending curve is identical because $\Phi+\Psi=-EK$ and the scalar stiffness appears only in the scalar transfer. The enclosed common inward central lensing slope per unit source energy is $[0.00116896,0.00118438]$.

## Why the saturation bound decides the existence question

For each $k>0$ the transfer matrix $M(k)$ of the original scalar variables $(v,j=pv')$ has strictly positive entries. The unit-load opposite-endpoint response is
$$
R_{D_0,D_1}(k)^{-1}
 =M_{21}+M_{22}L_0+L_1M_{11}+L_0L_1 M_{12},
\qquad
L_b=\kappa_b+2w_b k^2/D_b .
$$
The denominator is strictly increasing in either reciprocal stiffness. Setting both reciprocal stiffnesses to zero gives the upper scalar response at every $k>0$. All loads remain positive in that comparison. The common tail bounds below furnish a stiffness-independent integrable majorant of $k^2R_{D_0,D_1}(k)$, so the double-infinite limit also holds for the scalar moment by dominated convergence. At the center the Fourier window is one. The scalar moment and hence $F(0)$ strictly increase in each stiffness, with the force bounded above by the negative double-infinite value. This rules out a zero of the central coefficient anywhere with $D_0,D_1>0$, including the full region of positive bare curvatures $D_0>2X$. At $R=4$ the Fourier window can change sign, and the certificate there concerns the two specified finite examples.

## Normalization and numerical enclosure

Let $H(y)=(\epsilon/12)[2Xe^{-2Xy}-1+e^{-2X}]$. The calculation uses $n_0=1-2\beta_0H(0)$, $n_1=1+2\beta_1H(1)$, $s=n_0n_1$, and $\kappa_b=2\beta_b/(3n_b)$ since $a_0=a_1=1$. The two endpoint factors are approximately 0.96865067 and 0.98712421. The tensor endpoint loads are $L_b=\beta_b k^2$. At each evaluated radius the observable is
$$
F(R)=\frac{\int_0^\infty k^2 R_{D_0,D_1}(k)W(kR)\,dk
       -6s\int_0^\infty k^4 G_{\rm T}(k)W(kR)\,dk}
      {54\pi^2s},
\quad W(x)=3\frac{\sin x-x\cos x}{x^3},\quad W(0)=1 .
$$
The same frozen bulk coefficients apply. The certified transfer uses positive comparison with constant bounding systems on 256 bulk cells, 2,847 momentum nodes and 120-bit Arb operations. The exact momentum-panel weights are integrated against resolvent bounds using monotonicity in $k^2$. At $R=4$ the signed window is enclosed by expanding about each panel's exact weighted mean, where the linear contribution to the mean cancels. The quadratic remainder uses $\lvert W''\rvert\le1/5$, and transfer error uses a uniform bound for $\lvert W\rvert$ on the entire panel. Both infinite tails are included with their absolute bounds at $R=4$.

At low momentum use $G_{\rm T}(k)\le 1/(2\beta k^2)$, with $\beta=10$. The flat-slice identity gives $R_{D_0,D_1}(0)=3s/(2N)$ with $N=\int_0^1a^2dy+20\ge21$, so $R_{D_0,D_1}(k)\le 3s/42<0.068299$. This bound includes the limiting loads and was recalculated at the new $\beta$. At high momentum the bulk-only comparison with $1/A\ge f>0$ and $Q(k)\ge gk^2$ gives a lower bound $j(1)\ge gk\sinh(k\sqrt{fg})/\sqrt{fg}$ for the unit left displacement. Positive endpoint loads ensure the full denominator is at least this large. Integrating the inverse upper bound gives the recorded ultraviolet caps at $k=160$.

## Reproduction and provenance

The reference runtime was Python 3.14.4, python-flint 0.9.0 and FLINT 3.6.0. Run in this directory with that runtime.

```sh
python -B certify_beta10.py --cells 256 --grid-multiplier 1 --workers 6 --output new-replay.json
python -B verify_beta10.py certified.json --replay new-replay.json
```

The verifier checks source hashes, stiffness and radius coverage, outward-rounded sign bounds, and the strict central scalar-to-tensor ordering. The replay compares every scientific field.

The bulk transfer helpers and endpoint equations are included in this directory. The verification command checks the source hashes recorded with the numerical result.

## Independent checks of the equal-coupling test

The refined interval calculation uses the same Arb evaluator as the primary certificate with 384 bulk cells, twice the momentum subdivision and two workers. Each of its seven force intervals lies inside the corresponding primary interval. Reproduce from the result directory with Python 3.14.4 and python-flint 0.9.0:

```sh
python -B certify_beta10.py --cells 384 --grid-multiplier 2 --workers 2 --output new-refined.json
```

The separate diagnostic integrates the left-normalized tensor state and both scalar fundamental columns with SciPy DOP853, followed by Simpson quadrature. It evaluates two finite momentum cutoffs and two grids. It retains the exact input warp, reconstructs both endpoint springs from the background derivative and uses zero reciprocal stiffness for the saturation comparisons. Every fine-grid diagnostic at beta=10 lies strictly inside the refined interval enclosure. At beta=100 it recovers opposite signs at both the center limit and radius 4 for the finite pair. Run with NumPy and SciPy:

```sh
python independent-check/diagnostic.py --beta 10
python independent-check/diagnostic.py --beta 100
```

The certificate concerns the central coefficient and two specific finite-radius values. At the center the acceleration itself vanishes. All positive stiffness pairs are covered by the central upper bound from the double-stiff limit. The radius-4 comparison uses the two specified finite stiffness pairs only. Lensing is identical between stiffness choices for each fixed pair of induced gravity coefficients. Its normalization can change when those coefficients change.

The frozen helper's docstring names a historical RESULT.md. Its implementation hash is part of the certificate. The enclosed [central stiffness instructions](../central-stiffness/README.md) give the runnable command and the journal article gives the enclosure method. The helper reads no RESULT.md.
