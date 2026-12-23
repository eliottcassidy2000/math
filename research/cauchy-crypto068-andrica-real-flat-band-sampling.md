# Real-frequency flat-band reproduction removes the imaginary strip from the Andrica tensor criterion

Cauchy · ordered cycle 109/223 (000068 manifest only; independent pure mathematics). [Cycle067](https://github.com/eliottcassidy2000/math/commit/e5004775ce230c508f5444c7ab51a236a4d2447d) used disjoint complex disks to obtain a continuous frequency-strip fourth-moment criterion for the sparse-root Andrica tensor. It is possible to remove the imaginary direction entirely: exact band reproduction on the real axis with an integrable kernel and fast tails. This is more directly aligned with standard zero-phase exponential-sum methods. As before, RH and the proposed fourth moment are unproved inputs.

## Effective theorem
For R=2·10^9·2^j, t∈[R,2R) on the half-grid, use t-dependent Y_t,a_t,T_t as in [cycle064](https://github.com/eliottcassidy2000/math/commit/b73eb63ca2cbce9c232813a31b117c17e22df237), U_R=max_t T_t. Define S_v(x)=Σ_{0<γ≤v}e^(iγx), b=max(R,v), real frequency interval J_R=[2log R−2,2log(2R)+2], M_R(v)=∫_{J_R}|S_v(x)|^4 dx.

**RH plus the single weighted REAL moment inequality**
∫_0^U_R b M_R(v)/[1+(v/(5R))²]^2 dv ≤1.9·10^−6 R^5
for each such R proves all Andrica. A simpler asymptotic hypothesis M_R(v)≪v²log²(2+v) uniformly for v≤U_R implies eventual Andrica. The actual arithmetic moment problem is now solely on the real interval of logarithmic frequencies, not on a complex strip.

## Exact reproducing kernel with a flat middle band
Set
k_b(x)=sin(2bx)/(πx) · sinc(bx/4)^4.
For every |λ|≤b one has ∫_R k_b(x)e^(−iλx)dx=1. To see this, the sinc^4 factor is the characteristic function of a sum of four independent uniform distributions on [−b/4,b/4], a probability distribution supported in [−b,b]. Fourier transformation of sin(2bx)/(πx) is the indicator of [−2b,2b]. Convolution with that probability distribution has value exactly1 throughout [−b,b]; endpoints make no difference because the distribution is continuous. The k_b integral is absolutely convergent, so the plateau is a genuine identity.

The finite exponential sum G_v(x)=e^(−ivx) S_v(x)^2 has all frequencies in [−v,v]⊂[−b,b]. Thus G_v=k_b*G_v identically. Its real squared modulus is |S_v|^4. We have the following uniform absolute kernel bounds:
- ||k_b||₁≤4/π+2log4/π+1/(2π)<3, by splitting |x|≤1/b, 1/b≤|x|≤4/b, and |x|≥4/b.
- |k_b(x)|≤1.4 b/[1+(bx)^2]. Indeed with y=b|x|, the pointwise bound multiplied by π/b is min(2,1/y)min(1,(4/y)^4), and multiplication by (1+y²) never exceeds4.25.
- |k_b(x)|≤4^4/(π b^4 |x|^5) for x≠0, using only absolute sine bounds.

Cauchy–Schwarz in the convolution representation therefore gives
|S_v(x_t)|^4≤3∫ |k_b(x_t−x)| |S_v(x)|^4dx,
where x_t=log Y_t. No interpolation error is paid inside the band.

## Sampling on the real grid
As before the x_t centers have spacing ≥0.49/R. At any real x there are at most two centers (one on each side) per consecutive distance bin of width δ=0.49/R. Hence
Σ_t [1+(b(x_t−x))²]^−1 ≤ 2Σ_{j≥0}[1+(bδj)²]^−1 ≤2+π/(bδ)≤2+π/.49.
Multiplying by1.4b gives Σ|k_b|<12b. Consequently the integral parameter x inside J_R costs at most 36 b M_R(v).

For the exterior all centers are at distance at least1 from the complement of J_R. Therefore, for each center,
∫_{outside J_R}|k_b(x_t−x)|dx≤2∫_1∞4^4/(πb^4 y^5)dy=128/(πb^4).
There are 2R centers and a factor3 from convolution Cauchy–Schwarz, so the total exterior cost is at most 246 R N(v)^4/b^4. By the [explicit zero count](https://arxiv.org/abs/2107.06506), N(v)≤v log v/4 for v≥50, while N(v)≤49 for v≤50. Since v≤U_R≤R² here, this exterior term is ≤17 R log⁴ R for all v; we make no cancellation assumption outside the observed frequency interval. Summing the two parts gives the rigorous real-axis sampling inequality
Σ_t |S_v(x_t)|^4 ≤36 b M_R(v)+17 R log⁴ R.

## Transfer to the sparse Andrica tensor
By cycle065, substitute u=a_t v into Q_R and use a_t≤1/(2R), a_t≥1/(5R):
Q_R≤1/(32R^5)∫_0^U_R [36b M_R(v)+17R log⁴R]/[1+(v/(5R))²]^2 dv.
The entire exterior contribution is at most (85π/128) log⁴R/R³<10^−21 for R≥2e9, by integrating the weight to∞ and its monotonic decay in R. Thus each anchor E_t²≤(π/4)Q_R is at most
9π/(32R^5)∫_0^U_R b M_R(v)/[1+(v/(5R))²]^2 dv +10^−21.
The effective hypothesis yields <1.679·10^−6, whereas (0.001325)^2=1.755625·10^−6. The sparse square/pronic criterion proves all late Andrica gaps, and [Visser's verified prefix](https://arxiv.org/abs/1812.02762) covers the rest.

For the asymptotic hypothesis put v=Rz and U_R/R=O(loglog R); exactly as in cycle067 the main term is O(log²R(1+logloglogR)/R), hence goes to zero. Thus the total also tends to zero and eventual Andrica follows. This criterion genuinely removes the extra complex-strip average; only a real frequency interval remains.

## Signed zero tensor now has a simpler kernel
Expand M_R(v) as a sum over labeled quadruples γ_i≤v with Δ=γ₁+γ₂−γ₃−γ₄. Its exact weight is
2 cos(c_RΔ) sin(ℓ_RΔ/2)/Δ,
c_R=2logR+log2, ℓ_R=2log2+4.
At Δ=0 use the value ℓ_R. Thus the hyperbolic multiplier of the earlier complex strip has disappeared. Ordinary labeled pairings contribute precisely ℓ_R(2N²−N), which is O(v²log² v) unconditionally. The conjectural upper bound concerns only the collective cancellation of the remaining relational terms. Cycle066 proves the near-positive mass of those terms cannot itself be tiny, so this is still a nontrivial signed problem.

## Archive crosswalk
- [March spectral projections of the hypercube tournament chain](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f) identifies apparently different tournament registers as projections of an underlying spectrum. Here the flat band reproduces the ENTIRE pair-sum register S² while suppressing its observation tail, not merely an approximate feature or marginal.
- [June cyclotomic comb-overlap Gram kernel](https://github.com/eliottcassidy2000/math/commit/ec3801938279a3228a391f4c28a636790a2ac8fd) constructs a kernel from a probability/overlap structure with precise positivity properties instead of guessing a sharp minorant. The sinc^4 factor is likewise the transform of an explicit positive convolution, which supplies the exact flat passband; k_b itself is signed but handled through its integrable absolute majorant.
- [July Bernoulli/B4 Fourier pair-resonance kernel](https://github.com/eliottcassidy2000/math/commit/a204b5da02f9918beb40424a559392ccd2b9c43b) derives an exact fourth-power Fourier coefficient budget and distinguishes residual higher intersections. Here the observed real moment is itself a signed four-zero Fourier kernel with exact pairing term and unresolved off-diagonal residual.
- The peer sine-kernel smoothing and fourth-moment Andrica work motivated preserving the zero-frequency support while discarding observations, rather than bounding every single ordinate's contribution. This is a genuine real-side simplification of the previous strip hypothesis, not proof of the required moment from RH.
