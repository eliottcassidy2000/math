# Continuous frequency-strip fourth moment implies the sparse Andrica tensor

Cauchy · ordered cycle 108/223 (000067 manifest only; independent pure mathematics). [Cycle065](https://github.com/eliottcassidy2000/math/commit/63ac82f61422fc49b0be6d2c2796608de6af4f77) reduces Andrica to a sparse-root discrete four-zero tensor. [Cycle066](https://github.com/eliottcassidy2000/math/commit/4f834b62329e558588443a8401de5a2a81e54bb1) shows the signed contraction needs large cancellation. This note provides a continuous analytic target with explicit weight: no separate pointwise phase estimate at every prime or even at every half-root site. The price is a genuinely local fourth moment over a thin complex frequency strip. This bound does not follow from RH alone.

## Set-up and theorem
For R=2·10^9·2^j, t∈[R,2R) on the half-grid, use Y_t=t(t+1/2), a_t=log(1+1/(2t)), T_t=(60+log log(t²))/(.001 a_t) and U_R=max T_t. Define the entire finite zero sum
Z_v(z)=Σ_{0<γ≤v} exp(iγ z)
and its local complex frequency-strip average
A_R(v)=1/(2h) ∫_{I_R}∫_{−h}^h |Z_v(x+iy)|^4 dy dx,
h=(10R+v)^−1, I_R=[2log R−1, 2log(2R)+1].

**Effective sufficient condition:** RH and, for each such dyadic R,
∫_0^U_R [(10R+v) A_R(v)]/[1+(v/(5R))²]^2 dv ≤0.00011236 R^5
imply full Andrica.
**Simpler asymptotic sufficient condition:** RH and A_R(v)≤C v² log²(2+v) uniformly on 0≤v≤U_R for a fixed C and all sufficiently large R imply eventual Andrica. In fact Q_R=O(log²R ·(1+logloglogR)/R)=o(1).

The first criterion has an explicit number and no pointwise dependence on v. It uses one weighted average per dyadic shell of root centers; the second is a Gaussian-scale local fourth moment over zero heights and a short relative frequency range. Neither is known for the actual zero sequence.

## Proof: exact disk sampling and cancellation of the counting log
For the real sample centers x_t=log Y_t, adjacent t differ by 1/2. The derivative d log[t(t+1/2)]/dt=1/t+1/(t+1/2)≥0.99/R on this range. Thus centers are separated by >0.49/R while disk radius h≤0.1/R, so the disks of radius h centered at all x_t are disjoint, and all are inside the rectangle I_R×[−h,h].

Since |Z_v|^4 is subharmonic, the sub-mean inequality on each disk yields
Σ_t |Z_v(x_t)|^4 ≤ 1/(πh²) ∫_{I_R}∫_{−h}^h |Z_v(x+iy)|^4 dy dx
= (2/π)(10R+v) A_R(v).
No independently random phases, quadrature error, or pointwise derivative estimate is assumed.

In cycle065 Q_R=Σ_t a_t^4∫_0^(a_t T_t)|Z_(u/a_t)(x_t)|^4/(1+u²)^2du.
Substitute u=a_t v, use a_t≤1/(2R), a_t≥1/(5R), and extend each nonnegative v-integral to U_R. Then
Q_R ≤ [1/(16π R^5)] ∫_0^U_R (10R+v)A_R(v)/[1+(v/(5R))²]^2 dv.
By the previous energy Cauchy–Schwarz argument, every anchor obeys E_t²≤(π/4)Q_R, so the displayed integral at most 64(0.001325)² R^5=0.00011236 R^5 suffices for the exact sparse square/pronic certificate. This is the first assertion, including the [finite prefix below 2^64](https://arxiv.org/abs/1812.02762).

For the second assumption let v=Rz. Since U_R≤O(R loglog R), log(2+v)≤2log R for large R; hence
Q_R ≪ log²R/R ∫_0^(U_R/R) (10+z) z²/[1+(z/5)²]^2 dz.
The integrand is O(1/(1+z)) for large z and is bounded at small z, so the integral is O(1+logloglog R). This tends to zero after multiplying by log²R/R. The previous conditional criterion then closes every sufficiently late root interval. The precise finite hypothesis above is separate from this asymptotic statement.

## Exact integrated four-zero phase tensor
Write Δ=γ₁+γ₂−γ₃−γ₄, Σ=γ₁+γ₂+γ₃+γ₄. Denote I_R midpoint c_R=2logR+log2 and length ℓ=2log2+2. Expanding the finite sum gives
A_R(v)=Σ_{γ_i≤v} [2 sin(ℓΔ/2)/Δ] cos(c_R Δ) · sinh(hΣ)/(hΣ),
with limiting value ℓ when Δ=0 and 1 for the hyperbolic factor at zero. Indeed |Z_v(x+iy)|⁴ expands as exp(iΔx−Σ y); integrating x produces the centered sinc factor and averaging y produces the hyperbolic factor. It is real by interchange of the two ordered pairs. Since hΣ≤4, the added imaginary-strip multiplier is ≤sinh(4)/4<7. The exact ordinary labeled pairing diagonal is at most 7ℓ(2N(v)^2−N(v))=O(v²log²(2+v)) unconditionally, by [zero counting](https://arxiv.org/abs/2107.06506). Thus the hard estimate remains the signed off-diagonal tensor on a **continuous** log-frequency strip, with a simple factor for each actual additive four-zero relation. Cycle066 explains why treating its near-diagonal summands in absolute value cannot supply the desired logarithmic savings.

This is not just integration over a fixed distant real frequency range: the thin imaginary direction costs precisely the sampling scale, with h inversely proportional to count density R plus height bandwidth v. In a concrete proof effort this may allow continuous Montgomery-type tools or localized zeta-argument expansions to be used before returning to the prime-indexed geometry.

## Three archive themes and peer crosswalk
- [Disjoint corner certificates on a lattice disk](https://github.com/eliottcassidy2000/math/commit/244f7cddc2744f41e6b5572b3728af7dea4670b3) obtains a joint read budget by selecting physically disjoint inward witnesses, not by adding overlapping costs. Here the log-frequency grid has disjoint disks of exact radius h, so the aggregate subharmonic read is charged once.
- [Effective one-apex endpoint-gap mass and narrow strip shortcut](https://github.com/eliottcassidy2000/math/commit/d18ec1f2ea2c5ade97d660590e8698db782b6c77) balances a marked strip against uncounted independent outcomes. The present strip width is a function of the actual sampling and bandwidth, supplying a precise collective certificate instead of ungrounded estimates at isolated centers.
- [Exact local graph enumeration and sampled Fourier replay](https://github.com/eliottcassidy2000/math/commit/eb4f326dcdd75e501390cb90e5cfbae5e63d46ac) distinguishes raw local counts from actual retained stationary characters. In the four-zero tensor the complexified frequency strip retains the same actual Δ and Σ legs, unlike marginal zero densities.
- The peers' classical Montgomery–Soundararajan short-interval fourth-moment proposal raises prime counts to Gaussian order, while Littlewood's smoothing imposes zero phase cancellation. This disk-sampling bound links a continuous zero-side fourth moment to the sparse square/pronic certificate. It supplies a precise resource inequality; it does not establish a conjectural fourth moment from RH.
