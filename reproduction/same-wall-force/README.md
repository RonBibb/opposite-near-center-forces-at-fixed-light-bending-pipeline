# Visible-wall gravity and laboratory sensitivity to the interval length

At Paper G’s original warp and induced couplings, ordinary matter on boundary 0 attracts ordinary matter on boundary 0 at every separation. Its force relative to long-distance Newtonian gravity decreases from **2.98596033** to **1**. The reduced Eöt-Wash torque fits have higher profile statistics at intermediate interval lengths for both finite stiffness examples. On the small-L branch the first profile crossings occur at about **4.3 µm for the soft distant wall** and **5.2 µm for the stiff wall**. The calculations support reporting laboratory sensitivity under the unscreened linear model. A publication-grade confidence limit still needs the final run-level experimental fit and coverage check. [Experimental analysis](experiment/README.md)

## The transition

For fixed visible stiffness D₀ = 3, the soft and stiff cases have D₁ = 1/12 and 3, respectively. Both use β₀ = β₁ = 100, ε = 0.01 and X = 1.4107196860610394. The static source and probe are on the **same** wall. Positive massive-mode weights give a sum of attractive Yukawa forces and guarantee monotone weakening relative to the long-distance Newton force. The excess drops to half its short-distance value at 10.00 L and 7.70 L, respectively.

| Physical separation | Soft force / Newton | Stiff force / Newton |
|---|---:|---:|
| R = L | 2.706 | 2.701 |
| R = 5L | 2.368 | 2.241 |
| R = 10L | 1.993 | 1.811 |
| R = 20L | 1.436 | 1.304 |
| R = 50L | 1.032 | 1.009 |

Two numerical methods and separate interval enclosures checked the force. All 379 sampled values per case lie within their respective enclosures. The interval certificates apply to the force calculation. The laboratory fit is conditional and numerical. [Force figure](visible_wall_force.pdf) · [Sampled ratios with enclosures](force_selected.csv) · [Reproduction and proof](README.md)

## What the torsion balance resolves

The reduced fit integrates the model through the foil geometry to predict the 120th, 18th and 54th torque harmonics for 95 runs. The first increases of 3.84 in χ² from each model’s best fit are at 4.29 and 5.25 µm. An alternative reduction using the arXiv v1 figure and external calibration yields 4.16 and 5.15 µm. At L = 6 µm, the individual-run Δχ² values are **50.8** and **14.5**. The Newtonian limit remains consistent with the observations. Retesting the experiment’s own gravitational-strength single-Yukawa benchmark gives 39.3 µm in the individual-run reduction, compared with its published 38.6 µm. [Laboratory fit figure](experiment/torsion_fit.pdf) · [Fit and controls](experiment/README.md) · [Lee et al.](https://doi.org/10.1103/PhysRevLett.124.101101) · [Run data in Lee’s dissertation](https://hdl.handle.net/1773/45542)

Neither the free-amplitude shape comparison nor the gravity-normalized torque ratio supplies a global upper bound on L. At sufficiently large L, both the torsion balance and the separate gravitational calibrator sample the common short-distance inverse-square strength. That common factor cancels. A simplified calibrated apparatus illustrates a return to agreement around 0.7 m. Its location is more sensitive to calibration and modeling assumptions than the lower crossing. The result concerns the chosen normalizations. An independently determined mechanical torque scale and long-distance Newton constant would define a different comparison. [Calibration model and limitations](experiment/README.md)

To obtain a confidence interval one would need the final individual-run geometry and calibration, the transformation from tabulated to final model gaps, and coverage validation across both branches. The [experimental methods and controls](experiment/README.md) describe the available measurements and limits of the calculation.

# Same-wall force at the original warp

Ordinary matter on wall 0 creates an inward point-source force at every nonzero radius on wall 0. Relative to the Newtonian force calibrated at long distance, the strength falls strictly from **2.98596033** at short distance to **1** at long distance. The excess reaches half its short-distance value at approximately **10.00 L** for the soft distant wall and **7.70 L** for the stiff distant wall. These particular radii are numerical. The force ordering and both limiting strengths follow analytically.

| Pair separation | Distant wall $D_1=1/12$ | Distant wall $D_1=3$ |
|---:|---:|---:|
| $0.1L$ | 2.97347 | 2.97346 |
| $L$ | 2.70586 | 2.70058 |
| $2L$ | 2.57085 | 2.54136 |
| $5L$ | 2.36802 | 2.24078 |
| $10L$ | 1.99297 | 1.81089 |
| $20L$ | 1.43618 | 1.30384 |
| $50L$ | 1.03153 | 1.00920 |

The table gives numerical force ratios. [Representative table with certified intervals](force_selected.csv) · [Force plot PDF](visible_wall_force.pdf) · [All force samples](force.csv) · [Refined interval bounds](force_bounds_refined.csv)

## Benchmark and normalization

Use the occupied-wall junction response in the ordinary-matter section with flat induced slices, $X=1.4107196860610394$, $\epsilon=0.01$, $\beta_0=\beta_1=100$, and $a_0=a_1=1$. The inertial clock and physical rulers belong to wall 0. The two cases are $(D_0,D_1)=(3,1/12)$ and $(3,3)$. The interaction is linearized about the specified vacuum background and sourced by a static, small, conserved, nonrelativistic density on wall 0. Linear superposition gives the extended-body interaction at the same perturbative order. See the action and occupied-wall response in the accompanying article.

The formulas use the endpoint conventions of the accompanying article. The [independent limiting-coefficient check](../visible-wall/README.md) is included in this supplement.

Write $r=R/L$ and $k=k_{\mathrm{phys}}L$. $G_\infty$ is the physical same-wall Newton coupling obtained from the infrared pole at fixed $L$. The force magnitude between inertial masses $M_1,M_2$ at separation $R$ is $G_\infty M_1M_2\,\mathcal F(r)/R^2$. The fitted calibration uses the same underlying normalization for each geometry. The Newton coupling in the dimensionless manuscript variables is $1/(8\pi N)$.

## Exact real-space force

Let $u_j,v_i$ be radial eigenmodes normalized by the radial forms $B_{\mathrm T}[u_j]=B_{\mathrm S}[v_i]=1$, including their endpoint weights. The scalar mode then carries four-dimensional kinetic coefficient $9\mu_i^2$. The mode $u_0=1/\sqrt N$ is massless, the other dimensionless tensor masses are $m_j>0$, and the dimensionless scalar masses are $\mu_i>0$. The visible time potential per source strength $E$ in momentum space is

$$
\frac{\widehat\Phi_{00}}{E}
=-\frac23 G_{\mathrm T,00}(k)
+\frac{G_{\mathrm S,00}(k)}{9s_0^2 k^2}
-\frac{H_0}{3s_0 k^2}, \qquad s_0=1-2\beta_0 H_0.
$$

The scalar tables and scripts index the lightest scalar by 0. It is the mode called $\mu_1$ in the article.

Here $G_{\mathrm T,00}=\sum_j u_j(0)^2/(k^2+m_j^2)$, with $m_0=0$, and $G_{\mathrm S,00}=\sum_i v_i(0)^2/(k^2+\mu_i^2)$. Use

$$
\frac{G_{\mathrm S,00}(k)}{k^2}
=\frac{G_{\mathrm S,00}(0)}{k^2}
-\sum_i \frac{v_i(0)^2/\mu_i^2}{k^2+\mu_i^2}.
$$

This identity and $G_{\mathrm S,00}(0)=3s_0^2/(2N)+3H_0s_0$ combine the local displacement and the two massless residues into the single Newtonian pole $-1/(2Nk^2)$. Transform each remaining $1/(k^2+m^2)$ to $e^{-mr}/(4\pi r)$ and differentiate at $r>0$ to obtain

$$
\mathcal F(r)=1+\sum_{j\ge1}\alpha_{\mathrm T,j}(1+m_j r)e^{-m_jr}
+\sum_{i\ge0}\alpha_{\mathrm S,i}(1+\mu_i r)e^{-\mu_i r},
\quad
\alpha_{\mathrm T,j}=\frac{4N}{3}u_j(0)^2,\qquad
\alpha_{\mathrm S,i}=\frac{2N}{9s_0^2}\frac{v_i(0)^2}{\mu_i^2}.
$$

Thus a same-wall force experiment measures a positive mixture of Yukawa terms with common Newtonian calibration and individual physical ranges $L/m_j$ or $L/\mu_i$. The trace of a nontrivial eigenmode cannot vanish at wall 0 because the homogeneous boundary condition would force both initial Cauchy data to vanish. The amplitudes are positive. At $r>0$ one may differentiate termwise because the summable amplitudes multiply bounded exponentially decaying factors. With $g(x)=(1+x)e^{-x}$, $g'(x)=-xe^{-x}$, so the force ratio decreases strictly for all positive radii.

The coefficient sums are

$$
\sum_{j\ge1}\alpha_{\mathrm T,j}=\frac{4N}{3}\left(\frac1{d_0}-\frac1N\right),\qquad
\sum_i\alpha_{\mathrm S,i}=\frac{2N}{9s_0^2} G_{\mathrm S,00}(0).
$$

The first follows from completeness on the wall evaluation vector and the tensor zero mode. The second follows from the static scalar resolvent. The sums give the short-distance limit by dominated convergence, and the positive mass gap gives the long-distance limit. The limits agree with the ordinary-matter section’s Fourier-coefficient asymptotes.

### Distant-wall stiffness orders the real-space force

At fixed $D_0$, softening wall 1 increases its scalar kinetic atom by $\delta\rho_1>0$. The resolvent identity for this change at finite $k$ gives

$$
G^{\rm soft}_{\mathrm S,00}(k)-G^{\rm stiff}_{\mathrm S,00}(k)
= -\delta\rho_1 k^2 G^{\rm soft}_{\mathrm S,01}(k)G^{\rm stiff}_{\mathrm S,10}(k).
$$

This difference cancels the $1/k^2$ in the potential difference. Each scalar cross-wall resolvent is a Laplace integral in $k^2$ of its off-diagonal heat matrix element. The scalar form preserves positivity under its heat semigroup because scalar bulk energy, positive endpoint springs and endpoint trace masses obey the absolute-value form criterion. Hence both Laplace weights are nonnegative. Each integral is nonzero because the scalar transfer between the endpoints is strictly positive. Their product transforms into a positive mixture of Gaussians with heat times $t+u$. Multiplying by $-\delta\rho_1/(9s_0^2)$ gives a potential difference whose outward derivative is positive for $r>0$. The soft distant wall therefore strengthens the visible-wall point attraction at every finite separation. A torque harmonic still involves signed angular weights and additional calibration parameters.

### Light scales

| Sector and case | Dimensionless mass | Range in units of $L$ | Relative Yukawa strength |
|---|---:|---:|---:|
| Common tensor | 0.141350 | 7.074643 | 1.337770 |
| Soft scalar, lightest | 0.081424 | 12.281428 | 0.258141 |
| Soft scalar, next | 2.189788 | 0.456665 | 0.328607 |
| Stiff scalar, lightest | 0.403832 | 2.476280 | 0.285750 |
| Stiff scalar, next | 2.304840 | 0.433870 | 0.313079 |

These modes were enclosed by outwards-rounded interval calculations. The common tensor already has a range of about $7.07 L$. The transition of the real-space force depends on the amplitudes and all modal ranges. [Full sampled spectrum](modes.csv) · [Refined light-mode certificate](certified_light_refined.json)

## Numerical calculation and interval checks

The finite-element calculation uses piecewise linear functions, consistent two-point quadrature in each element and the exact two endpoint atoms. A separate continuous shooting calculation starts from the left boundary condition and checks sign-changing brackets for the light and intermediate modes. It integrates kinetic norms including both endpoint atoms. These two methods have different discretizations. The mode search in the floating-point shooting calculation is seeded with the finite-element results. The interval light-mode count below is independent of that seed. [Spectral calculation](force.py)

The fine floating calculation uses 16,384 elements, 146 radial modes per sector including the massless tensor mode, and shooting for radial indices below 14. The baseline uses 4,096 elements, 48 radial modes and shooting below index 7. Both use modal Yukawa transforms, so neither requires oscillatory quadrature. At very small radii the calculation estimates the omitted part from the $m^{-2}$ tensor and $m^{-4}$ scalar large-mode envelopes. It continues each envelope as a density starting halfway between the last retained mass and the estimated next one and normalizes it to the residual amplitude. These powers follow from high-mode endpoint trace suppression by the nonzero kinetic atoms. The envelope continuation is a numerical estimate. Both raw and tail-corrected values are supplied. The corrected force estimates changed by less than $2.2\times10^{-9}$ between truncations on the sampled grid. Continuous shooting and the pure finite-element sum differ by less than $4.6\times10^{-9}$ for the same refined truncation. [Verification output](verification.json)

A third numerical check evaluates the diagonal spacelike Green functions by right-to-left Riccati integration, independently of the eigenvalues. The spectral sum agrees with this response within the estimated positive high-mass remainder at $k=0.03,0.1,0.3,1,10,100$ for both cases. At $k=0.003$ the direct-minus-spectral difference is around $1.5\times10^{-13}$, larger than the predicted modal remainder there and below the requested direct integration tolerance. [Momentum checks](momentum_crosscheck.csv)

### Rigorous modal remainder and force band

Let $A,W$ be the interior derivative and kinetic coefficients in either sector and $Q$ the zero-momentum interior potential term. The Liouville coordinate $t=\int_0^y a^{-1}dy$ has length at most 1 and the Dirichlet potential is $Q/W+(\log f)_{tt}+(\log f)_t^2$ for $f=(AW)^{1/4}$. In the tensor form $f=a^{3/2}$. Its potential is at least $-\epsilon X^2 e^{\epsilon/6}/2>-0.01$, since $H'=-\epsilon X^2 e^{-2Xy}/3$. In the scalar form $f=a^{-3/2}/|\phi'|$. The derivative terms give $a^2[(X-3H/2)(X-H/2)-3H'/2]$, which is positive for the given $X$ and warp, and $Q/W\ge0$. The forms restricted to zero endpoint traces thus have squared masses at least $\pi^2 j^2-0.01$ for $j=1,2,\dots$. The restriction has codimension 2 in the full radial form. By min–max, the first omitted mass after retaining indices $0,\dots,J-1$ is at least $\sqrt{\pi^2(J-1)^2-0.01}$. A set of omitted weights $\alpha_{\rm tail}$ contributes between zero and $\alpha_{\rm tail}g(r\sqrt{\pi^2(J-1)^2-0.01})$ for $J\ge2$. Positivity makes the coefficient sums useful even when only the light subset is enclosed.

The interval solver integrates the low-mass radial equation using Arb Taylor coefficients with a Cauchy bound on every omitted local remainder. The coefficients are analytic on local complex disks of radius $1/8$. If $M$ bounds the matrix infinity norm on a disk with initial state $z$, then $\|z\|_\infty e^{M/8}$ bounds the local solution there. The resulting geometric bound controls the Taylor remainders of the radial solution and its mass-parameter derivative. For trial $\lambda=m^2$ below the lower Dirichlet eigenvalue, the negative inertia of the two-by-two endpoint Schur matrix counts the full modes below $\lambda$. Its diagonal and off-diagonal terms are computed from the bounded fundamental matrix. At the enclosed eigenvalue, the derivative of the terminal residual normalizes the mode with both endpoint atoms. In particular, for $u(0)=1$, residual $F(\lambda)=j(1)+(\kappa_1-\lambda h_1)u(1)$, and initial $j(0)=\kappa_0-\lambda h_0$, the kinetic norm equals $-u(1)F'(\lambda)$. The flux Lagrange identity gives this equality with the eigenvalue-dependent boundary terms included. [Interval solver](certify_light.py)

The certified force ranges use the first two radial indices in each sector, with index 0 in the tensor sector supplied analytically, and the coefficient sums with the explicit mass floor $\sqrt{\pi^2-0.01}$ for all remaining modes. They are wider at $r$ around 0.1–2 than the numerical refinement comparison. All 379 sampled fine estimates in each stiffness case lie within the certified ranges. [Refined interval bounds](force_bounds_refined.csv) · [Baseline interval bounds](force_bounds.csv)

The force range also uses a short-distance lower bound. In momentum space, let $\mathcal M(k)=-2Nk^2\widehat\Phi_{00}/E$, so $\mathcal M(k)=1+\sum\alpha k^2/(k^2+m^2)$. The bound $1-g(x)\le\min\{x^2/2,1\}\le(3/2)x^2/(1+x^2)$ gives $\mathcal F(0)-\mathcal F(r)\le(3/2)[\mathcal M(\infty)-\mathcal M(1/r)]$. In the diagonal tensor energy minimum for fixed $u(0)=1$, the trial $u=e^{-ky}$ bounds the energy beyond $d_0k^2$ by $\tfrac12k(e^{\epsilon/3}+e^{\epsilon/6})+d_1k^2 e^{-2k}$. The positive scalar energy gives $G_{\mathrm S,00}(k)\le1/(\rho_0 k^2)$. These explicit bounds give an $O(r)$ approach to the common short-distance force, independently of floating high-mode amplitudes.

## Replay

The floating runs used Python 3.14.4, NumPy 2.5.1, SciPy 1.18.0 and Matplotlib 3.11.1. The interval run used python-flint 0.9.0. Each numerical run limits native libraries to one thread. The interval runs set the Arb thread count to one.

```bash
python3 -B force.py --audit
python3 -B force.py --elements 4096 --modes 48 --shoots 7 --tolerance 5e-13 --label _baseline --audit
python3 -B certify_light.py
python3 -B certify_light.py --cells 192 --degree 19 --lambda-radius 1e-12 --label _refined
python3 -B verify_force.py
python3 -B force_plot.py
```
