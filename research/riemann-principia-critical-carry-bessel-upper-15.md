# A Bessel-kernel bound below 15 for critical integer carries

Continue the [slow-tail construction](https://github.com/eliottcassidy2000/math/blob/f5ab3cb9355903642181e5aa10e20b95d5bfec71/research/riemann-principia-critical-carry-cubic-upper-21-smooth-blocks.md) and [Nemenyi's integrated Chebyshev estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797903393636909). Put τ=ln(17)/ln(81/64), and let ρ>0 be defined by Σ_(k≥0) ρ^k/(k!)²=2. Then the unrestricted signed carry model satisfies
```
limsup L_min(r)/r³ ≤ τ/ρ ≈ 14.7190331135.
```
This improves 20.196 by estimating **one exterior evaluation kernel** instead of separately bounding interior evaluation and exterior extrapolation.

Use the same stationary trapezoids, with block width w fixed, M=wJ=C r³+O(w), block averages ℓ_j, and A the sum of the trapezoid weights in one block. The support function of the real amplitude box is c b A Σ |ℓ_j(p)|. For any fixed c<1 we can make h, then w, large enough so that c(17+64/h)<17 and A/w is as close to 1 as desired. The prior rounding lemma still moves digits by o(b).

Use the degree-<r shifted Legendre basis ψ, orthonormal for dt/M on the tail interval. Let G be the matrix of the inner product (1/J)Σ ℓ_j(p)ℓ_j(q). The L² block-average estimate from the earlier note implies ||G−I||=O(wr²/M); use the corresponding estimate for squared norms and polarization. In particular G is invertible for large r. The exact discrete dual evaluation is
```
p(x) = (1/J) Σ_j ℓ_j(p) ψ(x)^T G^(−1) ℓ_j(ψ).
```
The normalized vector ψ has norm at most r on the interval. At distance O(r) to its left, each ordinary Legendre value is O(1) by Chebyshev extrapolation from [−1,1], so the normalized vector still has norm O(r). Hence replacing G^(−1) by I in the kernel costs O(r) uniformly on the ramp. Positivity of the trapezoid weights and |P_i|≤1 on [−1,1] give the bound
```
|ψ(x)^T G^(−1) ℓ_j(ψ)| ≤ Σ_(i<r) (2i+1) P_i(1+2u/M) + O(r)
```
where u is distance to the left. Here Legendre parity removes the left-end sign. The error is uniform over the j's.

For u=vr with v in a fixed compact interval, the last sum divided by r² converges uniformly to
```
F(v/C) = Σ_(k≥0) (v/C)^k/[k!(k+1)!].
```
Indeed expand P_i(1+2u/M) as Σ_k binom(i,k)binom(i+k,k)(u/M)^k. This identity follows by expanding Rodrigues' formula at 1. At fixed k the normalized sum tends to the integral with weight 2t on 0≤t≤1, giving the factor 1/(k+1). The series is uniformly dominated by Σ_k L^k/(k!)² on each compact v range, since i+k≤2r. This also justifies integration of the limit.

On the integer ramp |y_i|≤b and there are at most (τ+o(1))r sites. Sum the kernel bound and use r³/J→w/C. The target ramp functional divided by b w Σ |ℓ_j(p)| has limsup at most
```
integral_0^(τ/C) F(v) dv = Σ_(k≥1) (τ/C)^k/(k!)².
```
The exterior signed geometric demand is still lower order: it is O(b S) by the previous Chebyshev estimate, and S≤(1+o(1))r² w Σ|ℓ_j(p)|/M. For any C>τ/ρ the displayed series is strictly below 1; select fixed c,h,w so that the amplitude support cA/w is strictly above it. Separation and Hasse-quotient rounding now give L_min≤C r³+O(r+w). Taking all C>τ/ρ supplies the stated limsup. No claim is made about a matching constant or the pinned phase.
