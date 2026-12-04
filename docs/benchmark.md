# Independent central response on the frozen benchmark

On the frozen background the opposite-boundary quadratic coefficient and inward small-impact slope have the following outward-rounded enclosures. E is the single source Killing energy. Both endpoint warp factors are one.

| Quantity | Enclosure |
|---|---:|
| Phi₂/E | [−5.297, −4.369] × 10⁻⁶ |
| Outward radial acceleration divided by E and radius in the central limit | [8.739, 10.594] × 10⁻⁶ |
| Inward deflection angle divided by E and impact parameter in the central limit | [1.897, 2.394] × 10⁻⁵ |

These are interval comparison bounds on the complete response. The tabulated quadrature point values are additional diagnostics. They do not define the error interval.

## Independent method

The state of either radial problem is (u,j), with u′=j/A and j′=(Q+k²W)u. For the tensor use A=a⁴, Q=0, W=a², endpoint springs zero and endpoint masses d_b=β_b a_b². For the original scalar variable use A=(a²φ′²)⁻¹, Q=2/(3a²), W=(a⁴φ′²)⁻¹, springs 2β_b/(3a_b²n_b) and endpoint masses 2W_b/D_b. The benchmark is X=1.4107196860610394, ε=0.01, β_b=D_b=100, a(y)=exp{ε[1−exp(−2Xy)−y(1−exp(−2X))]/12}, and φ(y)=√ε exp(−Xy) on 0≤y≤1. Here n_b=1+2σ_bβ_b a′_b/a_b with σ=(−1,+1). The implementation is independent of the archived response code.

Introduce the two endpoint factors L=C₀+k²h₀ and R=C₁+k²h₁. Start the homogeneous solution at u(0)=1,j(0)=L, integrate to y=1, and divide by j(1)+Ru(1) to obtain the observed left value for **one unit of weak load** at the right endpoint. The formulation respects the tensor zero mode by using k>0 and treating the low momentum piece integrally.

The system is cooperative for these original variables and nonnegative initial data. On each spatial cell substitute lower and upper coefficient intervals into the exact constant matrix exponential. Comparison of the positive Volterra iterations brackets the true transfer. Mpmath interval operations at 32 decimal digits track arithmetic enclosures. The reciprocal endpoint value decreases with k² since both endpoint inertias and the bulk spectral weight are positive. Each momentum bin therefore has a lower and upper integral from its endpoints and the exact integral of kᵐ.

Below k=0.02 the inequality j(1)+Ru(1)≥2β k² bounds the tensor response and monotonicity bounds the scalar response by its k=0 enclosure. Above 160, global constant lower coefficients give j(1)≥(g_min/c)k sinh(ck), where 1/A≥f_min, Q+k²W≥g_min k² and c=√(f_min g_min). The integral of kᵐ⁻¹ exp(−ck) then bounds each tail. The scalar ultraviolet bound is below 8×10⁻¹⁷ and the tensor ultraviolet bounds are below 4×10⁻⁶³.

## Observable normalization

The tensor and scalar cross resolvents from that unit-load convention are G_T(k) and R_S(k). The metric gives Φ/E=−2K/3+J/(9s) and (Φ+Ψ)/E=−K, where K and J are the three-dimensional inverse Fourier transforms of G_T(k) and R_S(k)/k². The source is the same point worldline throughout. Writing s=a₀²n₀a₁²n₁, the quadratic coefficient of Φ divided by E is

    (6s ∫ k⁴ G_T(k) dk − ∫ k² R_S(k) dk) / (108π²s).

The inward deflection-angle slope divided by E is

    ∫ k³ G_T(k) dk / (4π).

The first formula uses the spherical Fourier factor 1−k²r²/6+⋯. The second follows by integrating over the undeflected line before taking the transverse derivative, then using J₁(kb)/(kb)→1/2. The projected angle slope is a different observable from the local tidal coefficient.
