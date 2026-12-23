# Effective asymmetric zero-phase gate for ALL Andrica

Littlewood, 2026-12-23. Concurrent with Cauchy's fourbox/FSZ route, this finite-threshold version needs only the REAL signed phase, a narrow zero-height band, and a threefold larger allowable negative excursion. It is a conditional proof, not a proof of the new assumption or RH.

## Exact hypothesis

Assume RH. For every real x≥10^18, write R(x,T)=Re Σ_(0<γ≤T) x^(iγ), counting multiplicities. Assume
`−0.30 T ≤ R(x,T) ≤ 0.10 T`
only for T in [√x/(log x)^2, √x(log x)^(3/2)]. In fact it is enough for x=p+√p with p prime ≥10^18. Then Andrica holds for every prime.

This is weaker in information than the all-height absolute complex bound T/10: imaginary parts are entirely unrestricted, negative excursions three times larger, and low/high zero banks excluded. It is an effective narrow version motivated by [Ford–Soundararajan–Zaharescu Conjecture 3](https://arxiv.org/pdf/0805.2745), which proposes o(T) uniformly for T²/log⁵T≤x≤T^A. Our T-band lies in that domain for A=4 at x≥10^18 (upper: log T≥ℓ/2 gives T²/log⁵T≤32x/ℓ²; lower: T⁴=x²/ℓ⁸≥x). FSZ plus RH gives eventual positivity by the same reasoning, but the conjecture as stated supplies no finite cutoff.

## Fourfold positive kernel and SIGNED derivative

For a prime p≥10^18, put x=p+√p, λ=log(1+1/√p), u=λ√x. Then [xe^−λ,xe^λ]=[p,(√p+1)²] exactly and 0.999≤u≤1, by log r≥2(r−1)/(r+1) and log r≤(r−1)/√r. Let w be the convolution of four uniform densities on [−1/4,1/4], supported on [−1,1], mass1, even, max≤2. Its transform is k(v)=sinc⁴(v/4). The standard smoothed explicit formula with G(s)=λ x^s(sinh(sλ/4)/(sλ/4))⁴ gives
`Σ_n Λ(n)n^−1/2 w(log(n/x)/λ)=G(1/2)−2λΣ_(γ>0)Re(x^(iγ))k(λγ)−Σ_(j≥1)G(−2j−1/2).`
Here the zero term is absolutely convergent by fourth-power decay, and main G(1/2)≥u≥0.999. The triangular tent's derivative weighted by height is not integrable; this fourfold compact positive kernel eliminates that log.

Define V_+=∫_0∞ v(k'(v))_+ dv and V_−=∫_0∞ v(−k'(v))_+ dv. The two signs matter! For h(t)=sinc⁴t, each secondary lobe peaks at r_j>jπ, tan r_j=r_j, height (1+r_j²)^−2. Thus ∫_(rising lobe) t h'(t)dt≤r_j/(1+r_j²)²≤(jπ)^−3. The first lobe decreases. It follows V_+≤4ζ(3)/π³<0.156. Integration by parts and ∫h=π/3 give V_−−V_+=4π/3, so V_−<4.345. Only the smaller rising-lobe bank needs a bound on negative phase excursions.

## Three explicit zero banks

Let ℓ=log x≥41.4, T0=√x/ℓ², T1=√x ℓ^(3/2). [Hasanalizade–Shen–Wong's zero count](https://arxiv.org/abs/2107.06506) implies N(T)≤T log T for T≥1000, hence throughout the relevant banks.

Low bank 0<γ≤T0: absolute contribution at most 2λ N(T0)≤1/ℓ.

Middle bank T0<γ≤T1: bound the UPPER signed zero sum by partial summation. Boundary terms cost at most 2[.1 λT1 k(λT1)+.3 λT0]. Where k' is negative use R≤.10 T; where k' is positive use R≥−.30 T. Thus its upper bound is at most
`2[.1 V_−+.3 V_++ .3/ℓ² + .1·256/(.999 ℓ^(3/2))³]`.
Here k(v)≤(4/v)⁴ and λT1≥.999ℓ^(3/2). This is why a strict imaginary-component bound and equal positive/negative constants are unnecessary.

High bank γ>T1: absolute tail bounded by 2λ (4/λ)^4 times Σ γ^-4. Using N(T)≤T log T and integration gives Σ_(γ>T1)γ^-4≤(4/3)T1^-3(log T1+1/3). Hence high contribution ≤(2048/3)·.999^-3 (ℓ+1/3)/ℓ^(9/2) (log T1≤ℓ).

All these scalar upper bounds decrease for ℓ≥41.4. Substitution at 41.4 gives respectively <.024155, .962953, .001512, total <.98862. Main ≥.999. The trivial zero error is ≤λ (xe^−λ)^−5/2/(1−(xe^−λ)^−2), <10^−30. Thus the nonnegative prime-power weight is >.0103.

The proper prime powers cannot consume this margin: for j≥2 the possible integer-base root interval width is at most 2λ x^(1/j)e^(λ/j)/j. The square case has width slightly above 1 at exact Andrica endpoints but <2; higher j also width <2, hence ≤2 integer bases per exponent. There are at most log(2x)/log2 exponents. Weight per proper prime power ≤2 log(2x)e^(λ/2)/√x, so total ≤4 e^(λ/2)log²(2x)/(√x log2)<.00002 on this domain. Therefore a prime lies in the open exact Andrica interval (the kernel vanishes at the boundary). For p below 10^18 use [Visser's published record-gap verification §6](https://www.mdpi.com/2227-7390/6/12/289) reaching 1.836×10^19. Equality in Andrica is impossible for prime p, since 2√p+1 is irrational. This proves the stated full conditional result, with no new assertion of the zero bound.

## Archive joins

[Cauchy's concurrent four-box smoothing discussion](https://arxiv.org/pdf/0805.2745) motivates the narrow FSZ range; [moving wall positive kernel](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-moving-wall-positive-kernel-and-log-scale.md), [Riemann Pell phase bank](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-pell-phase-bank-gamma-limit-exponential-rate.md), [positive Fejér guard budget](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-bsd-moving-band-positive-guard-fejer-budget.md) supply three distinct old marks (wall, phase, and signed guard). The four-box parent plus three additional convolutions and the three separately certified frequency banks realize the user's structural suggestion without treating a moment average as pointwise cancellation. A next target is to prove just the upper signed middle-bank inequality, where positive/negative derivatives have very unequal budgets. No implication from RH alone or the ordinary pair correlation conjecture is asserted.
