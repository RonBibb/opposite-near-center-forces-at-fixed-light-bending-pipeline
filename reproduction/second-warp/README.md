# Opposite projected forces on a second weak warp

The two original stiffness pairs still produce opposite first-order accelerations at four interval lengths when the warp parameter is doubled from ε = 0.01 to ε = 0.02. At the second warp both examples share exactly the same light-bending function at every positive impact parameter. The source is the same eternal, positive, minimally coupled point worldline at background rest on boundary 1. The receiving boundary 0 is empty, and the massive probe is released from rest. The observable is the derivative at zero source energy.

| Source wall stiffness | Outward-positive F(4) = a_R⁽¹⁾/(E R) | a_R⁽¹⁾/E at R = 4 | Direction |
| --- | ---: | ---: | --- |
| D₁ = 1/12 | [−3.658188812, −3.599678738] × 10⁻⁷ | [−1.463275525, −1.439871495] × 10⁻⁶ | Inward |
| D₁ = 3 | [+2.329075505, +2.425691697] × 10⁻⁷ | [+9.316302022, +9.702766787] × 10⁻⁷ | Outward |

The full interval endpoints are in [certified.json](certified.json). The calculation keeps X = 1.4107196860610394, β₀ = β₁ = 100, D₀ = 3, and the unit interval. The radius, two stiffnesses, source, meshes and decision rule were fixed before the force run. The first mesh resolved both signs. The result is for one further background and the specified radius, within the reduced linear model for the prescribed point source. A finite admitted source or a nonlinear error bound would require separate evidence.

## Background selection and admissibility

Let σ₀ = −1, σ₁ = +1 and Z = exp(−2X). Set φ(y) = √ε exp(−Xy), log a(y) = ε[1 − exp(−2Xy) − y(1 − Z)]/12 and H = a′/a. The exponent is strictly concave with equal zero endpoints, so the exponent doubles throughout the interior and 0 ≤ log a ≤ ε/12 there. Both endpoint scale factors equal one and E equals the proper rest mass of the specified source. Direct differentiation gives H′ = −φ′²/3 with H₀ > 0 > H₁.

The endpoint factors are n_b = 1 + 2σ_b β_b H_b. Evaluating only admissibility at ε = 0.1 gives n₀ ≈ −2.13493 and n₁ ≈ −0.28758. The first positive ε at which an endpoint factor vanishes is enclosed by [0.031898612066332877749672, 0.031898612066332877749673]. Doubling the warp exponent to ε = 0.02 gives n₀ in [0.37301347286176027519167, 0.37301347286176027519168] and n₁ in [0.74248429040928078413021, 0.74248429040928078413022].

At ε = 0.02 take W(φ) = ε(1 − Z)/4 − Xφ²/2 and V = W_φ²/2 − 2W²/3. Then φ′ = W_φ, H = −W/3, 6H² = φ′²/2 − V and φ″ + 4Hφ′ = V_φ. Impose U_b(φ_b) = 6σ_b H_b, U′_b(φ_b) = −2σ_b φ′_b and U″_b(φ_b) = D_b + 2σ_b X by a quadratic wall potential at each background field value. With outward extrinsic curvature K_μν = σ_b H_b γ_μν, these coefficients satisfy both vacuum boundary equations. The induced Einstein term vanishes on the flat slices. The wall tensions are enclosed near −0.00940480 and −0.00386274 in interval units. Changing D₁ varies only the second derivative of wall 1's potential, with unchanged value and first derivative at φ₁. The receiving curvature is 0.1785606278779212. The two source curvatures are approximately 2.9047727055 and 5.8214393721, all strictly positive. [Admissibility intervals](admissibility.json).

The tensor kinetic form has positive bulk weight a² and positive endpoint coefficients d_b = β_b. Its gradient form is nonnegative, with kernel consisting of the constants. For the scalar, p = 1/(a²φ′²), q = 2/(3a²), w = 1/(a⁴φ′²), κ_b = 2β_b/(3n_b) and ρ_b = 2w_b/D_b are positive. Therefore the scalar stiffness and kinetic forms are positive, including all boundary terms. The radial eigenvalue relation A_S[v] = μ² B_S[v] gives μ² > 0 and positive four-dimensional mode coefficient 9A_S[v]. These are the reduced linear tensor and scalar norms.

## Exact equality of the light-bending curves

The transverse traceless weak operator has bulk gradient coefficient a⁴, bulk momentum weight a² and endpoint loads β_b k². At this fixed warp these coefficients and the tensor projection of the conserved source are identical for both stiffnesses. The curvature variation changes only the scalar endpoint load κ₁ + k²ρ₁. The empty-wall metric is Φ/E = −2K/3 + J_S/(9s) and Ψ/E = −K/3 − J_S/(9s), where K is the tensor cross transform and s = n₀ n₁. Thus Φ + Ψ = −E K in both cases pointwise. The first-order deflection at any positive physical impact parameter integrates the same transverse gradient of Φ + Ψ on the same background null ray. This proves equality for the whole curve. In the 2D Fourier form the derivative uses k² G_T(k) J₁(kb), integrable at small k by the k⁻² tensor pole and at large k by the exponential transfer bound. G_T(k) is the tensor cross resolvent and J₁ is the ordinary Bessel function.

## Force enclosure and checks

For W_R(k) = 3[sin(kR) − kR cos(kR)]/(kR)³, let I_T = ∫ k⁴ G_T(k) W_R(k) dk and I_S = ∫ k² R_S(k) W_R(k) dk, over positive k. Differentiating the three-dimensional inverse transform gives F(R) = I_S/(54π²s) − I_T/(9π²). The common tensor contribution F_T(4) is in [−4.469385231, −4.417487464] × 10⁻⁷. The certified scalar contribution is smaller than its magnitude for the soft wall and larger for the stiff wall.

The 120-bit Arb calculation bounds the transfer on 1,024 equal bulk cells and 5,692 momentum panels between 0.005 and 160. For both sectors write u′ = j/A and j′ = Q(k)u. Coefficient lower and upper bounds give entrywise comparisons by positivity, with exact constant-cell exponentials evaluated in Arb. For left and right loads L₀ and L₁, the inverse transfer is M₂₁ + L₀ M₂₂ + L₁(M₁₁ + L₀ M₁₂), which increases with k². Its positive reciprocal on each momentum panel is bounded by the adjacent certified node values. The signed window is integrated using its Taylor expansion about the exact monomial-weighted panel mean. The first-order term drops out of the mean. The identity W(x) = (3/2)∫₀¹(1 − t²) cos(xt) dt gives |W| ≤ 1 and |W″| ≤ 1/5. A separate absolute bound on W over the panel multiplies the transfer uncertainty.

For k < 0.005, nonnegative flux and u ≥ 1 with u(0) = 1 bound G_T ≤ 1/(200k²) and R_S ≤ 1/(κ₀ + κ₁). For k > 160 put a_* = exp(ε/12). Global constants f ≤ 1/A and gk² ≤ Q use f = a_*⁻⁴, g = 1 for the tensor, and f = X²εZ, g = 1/(a_*⁴X²ε) for the scalar. Compare with the constant system started at (1,0) to give j(1) ≥ (gk/c)sinh(ck), c = √(fg). Integrating the resulting exponential upper bound gives absolute UV moment caps below 4.632 × 10⁻⁶³ for the tensor and 1.671 × 10⁻¹⁶ for the scalar. All tails are included in the reported intervals.

The independent floating-point check shoots the original equations directly with the loaded left initial conditions using DOP853, integrates the signed Bessel window by Simpson quadrature and uses two cutoff/mesh combinations. Both runs land inside the rigorous intervals for the tensor and scalar moments and both force values. The fine values of F(4) are −3.62884352042 × 10⁻⁷ and +2.37748188427 × 10⁻⁷. This check uses a distinct integration method. The full Arb replay agrees on every scientific field and on the hash of all dyadic node bounds. [Independent diagnostic](diagnostic.json), [saved certificate](certified.json).

## Regeneration and provenance

From this directory use Python 3.14.4 with python-flint 0.9.0 and FLINT 3.6.0. Retain the two upstream files in their included subdirectory. For the floating-point check use NumPy 2.4.6 and SciPy 1.17.1.

    python -B certify_second_warp.py --preflight --output preflight-replay.json
    python -B certify_second_warp.py --stage 1 --workers 2 --output certificate-replay.json
    env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B diagnostic.py > diagnostic-replay.json
    python -B verify.py --preflight preflight-replay.json --replay certificate-replay.json --diagnostic diagnostic-replay.json
    shasum -a 256 -c SHA256SUMS

The two unchanged Python modules in upstream supply the validated positive-transfer and finite-radius integration routines. The warp-dependent coefficients and loads are computed by certify_second_warp.py for this test. The two stiffness cases in each warp use the same tensor response. Comparing the deflection curve between different warps would be a distinct calculation.

SCOPE.md preserves the exact pre-run record bound to the certificate. This README and inputs.json give its parameters and decision rule in readable form. Only the first of the three predeclared meshes was needed. To check the distributed records without regenerating the transfer data, run `python3 -B verify.py`.
