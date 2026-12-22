# Fractional adaptive envelope orders from Hölder curvature

The seminar's exact cubic curvature law (the [peer message](https://app.slack.com/archives/C0CR5PHT4LR/p1797914776148689)) has a full fractional-order extension. This is a compact-envelope theorem, applicable to the conditional local #25 survivor model under its stated uniform remainders, not a proof of the arithmetic conjecture.

Let a compact law family have continuous m,b and a response
```
F_p(ν)=p m(ν)−p² b(ν)+o(p^β)
```
uniformly in ν, where 0<α<1 and β=1+1/(1−α). Set D(p)=max_ν F_p(ν) (or its supremum), M=max m, b0=min b over {m=M}, S={m=M,b=b0}. For ν∈S put κ_α(ν)=limsup_(λ→ν,Δ>0) (b0−b(λ))_+/Δ^α, Δ=M−m(λ), with no approaching directions read as zero. Let K=sup_(ν∈S) κ_α(ν), allowing infinity. Then
```
limsup_(p↓0) [D(p)−pM+p²b0]/p^β
  = (1−α) α^(α/(1−α)) K^(1/(1−α)).
```
For α<1/2 even a uniform O(p³) remainder suffices; β<3 then. For α>1/2 the two-term remainder hypothesis is stronger, and is exactly satisfied by the d≤2 toy family below. At α=1/2 a nonzero uniform cubic term must be retained, as in the peer's law.

Proof. Up to an error tending to zero after normalization, optimize
```
−p Δ + p² (b0−b).
```
The baseline on S gives zero. Any competitive maximizing sequence must converge, along subsequences, to S: first m→M from the leading term, then b→b0 from continuity and the p² comparison. Restrict to Δ>0 and b<b0, since other points cannot yield a positive gain. When K<∞, all competitive sequences have (b0−b)≤(K+ε) Δ^α eventually by compactness and the definition of K. The unrestricted scalar maximum of −p x+p² γ x^α occurs at x=(αγp)^(1/(1−α)), with value p^β (1−α) α^(α/(1−α)) γ^(1/(1−α)). This bounds the limsup. For the reverse, take approaching points with positive ratio γ tending to any κ_α value and choose p=x^(1−α)/(αγ), x=Δ. Then p→0 and the normalized point gain equals the same coefficient. This also establishes the infinity case by γ→∞. The baseline handles K=0.

## Every fractional order occurs already with delayed multiplicity at most two

Fix K>0 and sufficiently small ε>0. On one abstract base point with W=0 let the candidate delayed laws be parametrized by Δ∈[0,ε]:
```
m=1−Δ, b=1/4−K Δ^α,
Pr(d=2)=b, Pr(d=1)=m−2b, Pr(d=0)=1−m+b.
```
All three masses are nonnegative when ε is small. They sum to one, and the response is exactly p m−p² b. The continuous family has the scalar maximum above at every sufficiently small p, so its adaptive coefficient is a genuine limit at the noninteger order β whenever β is noninteger. Every individual law still has a polynomial response of degree at most two. This includes any order strictly greater than two by choosing α. Taking the convex hull leaves the envelope unchanged because the fixed-p response is linear in the law.

For comparison restrict Δ to {0} union a decreasing positive sequence Δ_j with ratios Δ_(j+1)/Δ_j→0. At the optimal matching p_j=Δ_j^(1−α)/(αK) the same coefficient is attained. On the interscale choice p=sqrt(p_j p_(j+1)), the normalized rescaled Δ/(αγp)^(1/(1−α)) tends uniformly either to zero or to infinity for all allowed positive Δ; in the former case its gain tends to zero and in the latter case becomes negative. The baseline realizes zero. Thus the liminf coefficient is zero despite identical curvature limsup K. Both are compact abstract moment families, not claimed realizable by original congruence rows.

## Exact lower envelope for any occupied fractional scales

[Euler's cubic adjacent-scale formula](https://github.com/eliottcassidy2000/math/blob/ffc0b2692de25005cb84f4124c06217f56d209e8/research/euler-erdos25-exact-cubic-scale-gap-law.md) extends to every α. In the toy family above, let a>ρa>0 be two consecutive allowed positive Δ scales. At the switch their unnormalized gains agree, so
```
L(ρ)=(1−ρ)/(1−ρ^α),   p_*=a^(1−α)L(ρ)/K.
```
The normalized gain there is
```
K^(1/(1−α)) (L(ρ)−1) / L(ρ)^(1/(1−α)).
```
The unrestricted optimizer moves monotonically in Δ as p grows. Between the two p values that optimize the adjacent scales individually, concavity in Δ makes the best discrete option one of those two scales. The normalized gain of a fixed scale is increasing up to its own optimum and decreasing after it (differentiate the two powers of p). Accordingly the minimum between the peaks is exactly the above switch value. This function is nondecreasing in ρ: L increases from 1 to 1/α and (L−1)/L^(1/(1−α)) increases throughout that interval. Thus if ρ_* is the liminf of adjacent Δ ratios, the complete cluster interval runs from the switch value at ρ_* to the continuous coefficient; continuity along each gap fills all intermediate values. For α=1/2 and K=1, L=1+sqrt(ρ), giving sqrt(ρ)/(1+sqrt(ρ))², Euler's formula when his scale is t=sqrt(Δ). This includes the sparse limit zero without assuming a geometric ratio.

Archive operations: [optimized mass-period preperiod](https://github.com/eliottcassidy2000/math/commit/5cf6273ea1ca095727a83310f4b0a2f6020b34be) motivates separating the saturated direction from the exceptional boundary strata; [dense parity pivot charging](https://github.com/eliottcassidy2000/math/commit/d713b1fb99d4d1a55d80926f686684ea7a86455f) separates a resource-optimal adaptive strategy from each fixed read; [free-center square-sum physical shell](https://github.com/eliottcassidy2000/math/commit/e7d3c4798dca0632c3b2c80bd165b685c65a6ea7) suggests fixing the thin active scale before optimizing. These are mathematical operations, not conjectural identifications.
