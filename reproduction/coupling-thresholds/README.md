# Distinct central and finite-radius coupling thresholds

At fixed D₀=D₁=3 on the original Paper G warp, the near-center force changes from inward to outward at a unique common coupling in [91.066, 91.232]. The R=4 acceleration changes in the same direction at a unique coupling in [96.326, 96.632]. These enclosures cover the path β₀=β₁=β from 10 through 100. The fixed positive point source is on wall 1, with the probe on wall 0. Both bare scalar curvatures are positive throughout.

| Observable | Certified sign-change bracket from force values | Enclosure after including the derivative bounds | Independent numerical estimate |
|---|---:|---:|---:|
| Near-center force coefficient | (91.05, 91.25) | [91.066, 91.232] | 91.14882 |
| Acceleration at R=4 | (96.30, 96.66) | [96.326, 96.632] | 96.47899 |

For every β strictly between 91.232 and 96.326, the radial acceleration of a probe released at rest is outward sufficiently near the center and inward at four interval lengths. The force therefore has at least one positive-radius zero below 4 in each such model. The central observable is the limit of F(R)=a(R)/(ER); a(0)=0 by symmetry. Changing β alters the tensor response, so the bending curve can vary along this coupling scan.

## Evidence and reproduction

- The force calculation below and [refined certificate](refined.json) include strict endpoint signs, all momentum and radius weights, and a contiguous cover outside each bracket.
- The derivative proof below and [derivative enclosures](derivative_bounds.json) cover all 90 closed unit intervals. Uniformly, the β derivatives of F(0) and F(4) exceed 4.87×10⁻⁸ and 5.37×10⁻⁹, respectively. This establishes uniqueness within [10,100].
- [Combined thresholds](contracted.json) use exact rational mean-value bounds from both force receipts and the derivative enclosures. Run `python3 combine.py derivative_bounds.json certified.json refined.json` to regenerate them.
- [Independent floating-point integration](diagnostic.py) and [results](diagnostic.json) use DOP853 on both bulk fundamental matrices and Simpson quadrature on two momentum meshes. Each estimated zero lies inside its certified interval. The centered numerical derivative at each box midpoint lies inside the corresponding certified derivative interval on both meshes.

The original warp and the sign conventions are specified in the accompanying article.

## Paper G common induced-gravity coupling brackets

The near-center force reverses at a smaller common coupling than the acceleration at R = 4. For the same source and both scalar stiffnesses D₀ = D₁ = 3, the refined certified near-center crossing is in (91.05, 91.25) and the R = 4 crossing is in (96.30, 96.66). Both are inward below their respective brackets and outward above them throughout [10, 100]. At every common coupling from 91.25 through 96.30 the near-center force is outward and the acceleration at R = 4 is inward.

The parameters are the original X = 1.4107196860610394 and ε = 0.01, with a₀ = a₁ = 1 and β = β₀ = β₁. The conserved source is the prescribed static positive point worldline on wall 1, with an empty receiver on wall 0. The induced Einstein terms vanish on the flat background slices, so changing their coefficients preserves the background solution. The two bare potential curvatures are 3 − 2X > 0 and 3 + 2X > 0.

## Signed bounds

Write F(R) = a_R^(1)(R)/(ER), with outward positive. F(0) is the regular coefficient of R in the acceleration per source energy. The acceleration itself vanishes at R = 0 by symmetry. The following bounds have been rounded outward from [refined.json](refined.json).

| Observable | Lower bracket endpoint | Upper bracket endpoint |
|---|---:|---:|
| F(0) | β = 91.05, [−1.20010 × 10⁻⁸, −1.11624 × 10⁻⁹] | β = 91.25, [1.26259 × 10⁻⁹, 1.21280 × 10⁻⁸] |
| F(4) | β = 96.30, [−2.28125 × 10⁻⁹, −2.12186 × 10⁻¹⁰] | β = 96.66, [2.25588 × 10⁻¹⁰, 2.28508 × 10⁻⁹] |

For the intermediate model at β = 95, F(0) lies in [2.35657, 2.46184] × 10⁻⁷ and F(4) lies in [−1.15909 × 10⁻⁸, −9.48646 × 10⁻⁹]. The source energy is positive, so at R = 4 the sign of F(4) is the sign of the acceleration. At any fixed model with F(0) > 0, continuity in R gives outward acceleration for sufficiently small positive R.

## Normalization and interval proof

For each β, the computation uses n₀ = 1 − 2βH₀, n₁ = 1 + 2βH₁, s = n₀n₁, and κ_b = 2β/(3n_b). Both endpoint factors remain strictly positive throughout [10, 100]. The bulk coefficients are fixed. Each tensor endpoint has load βk² and scalar endpoint b has load κ_b + 2w_b k²/3. The acceleration is F(R) = [I_S(R)/s − 6I_T(R)]/(54π²). The scalar moment I_S uses k²R_S(k) and the tensor moment I_T uses k⁴G_T(k), both integrated with the Fourier window W(kR). Here W(x) = 3(sin x − x cos x)/x³ and W(0) = 1. The model units, physical radius and source-energy normalization follow the manuscript.

For each sector the bulk equation in its original variable and flux is cooperative. On every bulk cell, two constant coefficient matrices bound the true system componentwise. Their exact exponentials give lower and upper transfer matrices with Arb rounding error included. These matrices depend on k and the warp and are shared across the full coupling range. For each fixed k > 0, positive loads and transfer entries give a reciprocal response denominator M₂₁ + M₂₂L₀ + L₁M₁₁ + L₀L₁M₁₂. The loads are nondecreasing in k² and in β, with ∂κ_b/∂β = 2/(3n_b²) > 0. The matrix entries are nondecreasing in k². Thus, on any momentum and coupling box, the response is enclosed by the corresponding low and high corner evaluations. These enclosures cover every interior coupling, including subdivisions used to check the sign of one force throughout the other's bracket.

At R = 0 the exact power moments of each momentum panel multiply the response bounds directly. At R = 4, the Fourier window can change sign. The exact k^p-weighted mean of each panel cancels the linear term in the window's Taylor expansion. The quadratic remainder uses |W″| ≤ 1/5 and the response uncertainty multiplies a uniform absolute bound on the window over the panel. At low k the tensor bound is G_T(k) ≤ 1/(2βk²) and the flat-slice identity is R_S(0) = 3s/(2N), with N ≥ 1 + 2β. For the high-k tail the same bulk comparison gives a bound that decays exponentially in k. Both infinite tails are included. The bounds are uniform on the entire coupling path and give an integrable majorant for the continuous integrands. Dominated convergence then gives continuity in β, so each pair of strict endpoint signs establishes a zero inside its bracket.

The refined enclosure certifies all exterior signs on [10, 100] using 12 inward and 8 outward coupling boxes for the center and 15 inward and 8 outward boxes at R = 4. The [initial enclosure](certified.json) establishes the same result with the wider brackets (90.65, 91.65) and (95.98, 96.98). The test concerns the static first-order prescribed point-source response.

## Reproduction

The reference runtime is Python 3.14.4, python-flint 0.9.0, and FLINT 3.6.0. The initial run used 2,048 bulk cells and 11,385 momentum nodes. The refinement used 4,096 cells and 22,769 nodes. From this directory, generate and verify fresh receipts.

```sh
python -B certify_beta_brackets.py --workers 6 --output new-replay.json
python -B verify_beta_brackets.py certified.json --replay new-replay.json
python -B certify_beta_brackets.py --cells 4096 --grid-multiplier 8 --workers 6 \
    --center 91.05 91.25 --radius-four 96.30 96.66 --output new-refined.json
python -B verify_beta_brackets.py refined.json --replay new-refined.json
```

The generator accepts an optional `--cache` path for reusing the beta-independent transfer matrices at fixed numerical settings. A run with the cache flag omitted computes the transfer matrices afresh. The verifier checks source hashes, exact rational endpoints, sign brackets, exterior coverage and equality of the scientific fields when supplied a replay.

The bulk transfer helpers and endpoint equations are included in this directory. The verification command checks the source hashes recorded with the numerical result.

## Uniqueness on the equal-coupling path

This check concerns the original warp at fixed positive source energy, both stiffnesses equal to 3, and both induced coefficients equal to the variable β. The observables are the regular central limit of F and F(4), where F(R) is the outward-positive linear acceleration divided by ER. The center acceleration itself vanishes by symmetry.

For a bulk fundamental matrix with entries a,b,c,d in row-major order, the opposite-endpoint resolvent is P=1/H, with H=c+dL₀+aL₁+bL₀L₁. The matrices are independent of β on the fixed warp. The tensor loads have derivative k². Each scalar load has derivative 2/(3nᵢ²), since its β-dependent part is 2β/(3nᵢ) and nᵢ=1+cᵢβ. Thus P′=−P²[(d+bL₁)L₀′+(a+bL₀)L₁′]. The force derivative integrates the scalar term k²(P′−Ps′/s)/s and the tensor term −6k⁴P′ against W(kR)/(54π²), with the appropriate sector's P in each term.

The calculation covers [10,100] by 90 closed unit boxes. On each momentum panel, positive iteration of the bulk system bounds all four entries throughout the panel by the lower transfer at the left endpoint and the upper transfer at the right endpoint. Arb arithmetic encloses each differentiated response throughout the product of the momentum panel and the coupling box. The integral uses the exact monomial weights for each sector. For R=4 the window enclosure uses its midpoint value and the bound |W′|≤3/8. Each sector is integrated with its own weight.

For either transfer, positivity gives 0≤H′/H≤L₀′/L₀+L₁′/L₁. This bounds the absolute tensor derivative by (2/β)P and the scalar derivative by (1/n₀+1/n₁)P/β. The scalar normalization contributes the additional |s′/s| term. Below the first momentum node the undifferentiated tensor response is bounded by 1/(2βk²) and the scalar by 1/(κ₀+κ₁). Beyond the last node the inherited constant-coefficient exponential comparison applies to both sectors. These integrable bounds justify differentiating under the integral throughout each closed coupling box. The output lists the outward-rounded bounds on both derivatives on every box.

Reproduction uses Python and python-flint 0.9.0, with the accompanying inherited_convex_stiffness.py. Run from the directory containing derivative.py.

```sh
python -B derivative.py --cells 256 --output derivative-replay.json
```

The separate floating-point check uses SciPy DOP853 for both fundamental matrices and Simpson quadrature on two meshes. Its output gives approximate zeros. The signs used to bracket the zeros come from the interval calculation.

The independent ODE diagnostic also evaluates centered finite differences at the midpoint of every coupling box. Both diagnostic meshes fall inside both derivative enclosures in every box. These point comparisons are cross-checks. The Arb bounds apply to the full boxes.

The combine.py script contracts each sign bracket by the mean-value theorem. For a certified point x inside a bracket, its unique root lies in x−F(x)/F′(I), where I covers that bracket. The script intersects these enclosures using exact rational arithmetic and reports the enclosing endpoints in thousandths of common β. The decimals printed for the numerical root estimates have no certificate at that precision.

The frozen helper's docstring names a historical RESULT.md. Its implementation hash is part of the certificate. The enclosed [central stiffness instructions](../central-stiffness/README.md) give the runnable command and the journal article gives the enclosure method. The helper reads no RESULT.md.
