# Paper G finite-radius force certificate

**The two locally convex examples have opposite first-order radial accelerations for every $0<R\le 4.375493$ in interval units.** The hard source wall ($D_1=3$) starts outward and has its first crossing at $4.375493<R_*<4.451566$. The soft source wall ($D_1=1/12$) remains inward through $R=4.465$. Both use $D_0=3$, the same prescribed positive point worldline at rest on boundary 1, an empty receiver on boundary 0, and the same tensor and full first-order bending response. The radial acceleration itself vanishes at the center by symmetry.

The result concerns static, first-order acceleration of a test probe initially at rest in the stabilized interval action and its interval normalization. A physical length calibration, an admitted finite-size matter state, nonlinear response, and the sign beyond the range investigated here lie outside this certificate.

## Evidence

| Quantity | Outward-rounded bounds |
|---|---|
| Soft limit of $a_R^{(1)}/(ER)$ at zero | $[-2.382202,-2.373155]\times10^{-6}$ |
| Hard limit of $a_R^{(1)}/(ER)$ at zero | $[5.058469,5.261152]\times10^{-7}$ |
| Hard $a_R^{(1)}/(ER)$ at $R=4.365$ | $[5.449614,41.540086]\times10^{-10}$ |
| Hard $a_R^{(1)}/(ER)$ at $R=4.465$ | $[-41.936350,-6.654209]\times10^{-10}$ |
| Hard $\partial_R [a_R^{(1)}/(ER)]$ on $[4.365,4.465]$ | $[-5.193507,-4.371317]\times10^{-8}$ |
| Soft $a_R^{(1)}/(ER)$ on $[4.365,4.465]$ | $[-3.623118,-3.417690]\times10^{-7}$ |

The raw receipt covers the punctured near-center interval through $R=1/4$, then 19 adjacent radius slabs through $R=4.365$. A three-slab derivative enclosure gives a simple crossing of the hard branch and its first sign change. Exact rational integration of the envelopes for the negative slope, from both signed endpoints, narrows the crossing interval. The hard limit at zero lies inside the archived $D_0=D_1=3$ interval $[5.0029186660,5.3167821346]\times10^{-7}$.

- [Raw Arb certificate](certified.json) records interval endpoints, critical settings, every slab, and input hashes.
- [Contracted bracket](contracted.json) records the strictly open crossing bound and the certified closed upper endpoint of the common range.
- [Force and root-bracket figure](figure/finite-radius-observables.pdf) and [caption](figure/README.md).
- [Main calculation](certify.py) and [verification and exact contraction](verify.py).
- [First higher-resolution attempt](unresolved-1024-cells-4.34-to-4.49.log) retained an unresolved left sign at 4.34 with 1,024 bulk cells and 5,693 momentum nodes. An initial 256-cell trial likewise had unresolved signs at 4.30 and 4.55.

## Observable and exact transfer

Write $F(R)=a_R^{(1)}(R)/(ER)$ for outward-positive acceleration. With $a_0=a_1=1$, the receiving metric gives
$$
F(R)=\frac{\int_0^\infty k^2 R_S(k)W(kR)\,dk -
6s\int_0^\infty k^4 G_T(k)W(kR)\,dk}{54\pi^2s},
\qquad
W(x)=3\frac{\sin x-x\cos x}{x^3},\qquad W(0)=1.
$$
This follows by differentiating the three-dimensional radial inverse transform of $\Phi/E=-2K/3+J_S/(9s)$, with $-\partial_R\Phi$ the acceleration at rest. It reduces to the central coefficient when $R\to 0$. The scalar perturbation cancels identically from $\Phi+\Psi=-EK$, and the varied stiffness only enters the scalar sector. Both actions have positive bare curvatures $U_0''=3-2X$ and $U_1''=D_1+2X$.

The original tensor and scalar systems have cooperative bulk transfer in $(u,j)$. A left-normalized vector $(1,L_0)$ gives $P(k)^{-1}=M_{21}+M_{22}L_0+L_1M_{11}+L_0L_1M_{12}$, with $P=G_T$ or $R_S$, tensor $L_b=\beta k^2$, and scalar $L_b=\kappa_b+2w_bk^2/D_b$. Original-variable lower and upper positive systems on 2,048 bulk cells bound the full transfer matrix by comparison. Their constant-cell exponentials are evaluated with 120-bit Arb balls. The denominator grows with $k^2$ by positivity of the system and its endpoint loads. Each momentum panel therefore encloses the entire transfer using the certified right-node lower bound and left-node upper bound, even when its window changes sign.

For a momentum weight $k^p$ on a panel, use its exact rational mass $m_p$, mean $\mu$, and variance $\sigma_k^2$. Write the transfer as $m\pm d$. For the window average the linear term about $\mu$ cancels. The contribution from $m$ is bounded using signed $W(\mu R)$ and remainder $R^2\sigma_k^2/10$. The contribution from transfer uncertainty is bounded independently by $d\sup |W|$ on the panel. The same calculation for the radius derivative uses $k^{p+1}W'$ and remainder $R^2\sigma_k^2/16$. The suprema use local window variation from the weighted mean, with global bounds as alternatives.

## Tails and continuity

The exact representation $W(x)=\tfrac32\int_0^1(1-t^2)\cos(xt)\,dt$ gives global bounds $1,3/8,1/5,1/8$ for $|W|,|W'|,|W''|,|W'''|$. Below $k=0.005$, use $G_T\le 1/(2\beta k^2)$ and $R_S(k)\le R_S(0)=3s/(2N)<1/200$. Above $k=160$, constants $f,g>0$ with $1/A\ge f$, $Q(k)\ge gk^2$ give $j(1)\ge gk\sinh(k\sqrt{fg})/\sqrt{fg}$ from the positive comparison system started at $(1,0)$. The inverse bound has an elementary exponential moment integral. Both tails are enclosed for the force and all derivatives used by the proof. Multiplying by additional powers of $k$ and the global window derivative bounds justifies differentiating under the integrals through third order.

The central enclosure and $W'(0)=0$ give $\lvert F(R)-F(0)\rvert\le M_2 R^2/2$, where $M_2$ bounds $\lvert F''\rvert$ globally. This proves strict signs for every $0<R\le1/4$. On any radius slab of width $\Delta R$, the function stays within $M_2(\Delta R)^2/8$ of the chord between its endpoint values. The first derivative uses the same chord bound with $M_3$ for $\lvert F'''\rvert$. Those bounds certify entire slabs in both cases. On the final slab collection the hard derivative is strictly negative throughout, so its endpoint signs imply a unique zero there. Its strict positivity at every earlier positive radius makes this the first zero outside the center.

## Reproduce

Requires Python 3.14.4 and python-flint 0.9.0 (FLINT 3.6.0 for the recorded local run). With that environment active, run from this directory:

```sh
python -B certify.py --cells 2048 --grid-multiplier 4 --workers 2 --left 4.365 --right 4.465 --output new-replay.json
python -B verify.py certified.json --replay new-replay.json
```

The replay recomputes all 11,385 node intervals and scientific receipt fields, including every slab. The verifier compares all fields other than runtime metadata, checks contiguous coverage and recorded signs, and recomputes the bracket using exact fractions.

## Spectrum, relative strength and stiffness curve

The signed diagnostic ratios at release radius 2, relative to the positive magnitude of the extrapolated far-field Newtonian law, are -0.03671 and +0.01190. The lowest scalar masses, in inverse interval lengths, are 0.08142 and 0.40383. The mass calculation uses the lowest generalized eigenvalue on a sequence of finite-element grids and a separate shooting calculation with the eigenvalue-dependent endpoint conditions. These are numerical diagnostics. The sign and first-zero results use the interval certificate.

See [diagnostic replay](crosscheck/README.md) for the two figures, scalar masses and stiffness curve. Figure 1 plots acceleration per source energy, equal to the release radius times the certified quantity. Figure 2 plots the estimated critical stiffness against receiving stiffness. The [earlier public pipeline](https://github.com/RonBibb/opposite-near-center-forces-at-fixed-light-bending-pipeline/tree/v1.0.0) contains the central-response benchmarks. This archive contains all inputs needed for the finite-radius checks.

The frozen helper's docstring names a historical RESULT.md. Its implementation hash is part of the certificate. The enclosed [central stiffness instructions](../central-stiffness/README.md) give the runnable command and the journal article gives the enclosure method. The helper reads no RESULT.md.
