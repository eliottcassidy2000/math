# Keep the exact dyadic-edge primes, smooth the rest of the cap hazard

The [one-step hazard](https://github.com/eliottcassidy2000/math/blob/5f3aaf38c9d9ae2a8b12c8fc48b9fcbdadb175c5/research/erdos-gilbreath-cap-one-step-hazard-pi-squared-24.md) has a smooth expansion until the depth is too close to a dyadic jump for direct prime-number-theorem smoothing. Separate the prefix instead: at **fixed distance from the jump** the nearby prime contribution stays exact, and the rest still has universal coefficients, including a third-order ζ(3) term.

Let n be the depth, x the largest power of two ≤n, k=2x−n, u=n/x, and L=log x (natural logs). Fix a sufficiently small absolute a>0 and put Δ=ceil(x exp(−a√L)), b=1+Δ/x. Work on 3x/2≤n≤2x−2 (inside the dyadic block). Define the explicit nearby-prime sum
```
S_n = Σ_(x+1<q≤x+Δ, q prime) log(1+1/(2q−3−n)).
```
For x sufficiently large, the upper end x+Δ is below n. The cap-survival hazard H_n=log(ρ_n/ρ_(n+1)) obeys, uniformly throughout this range,
```
H_n = S_n + (1/(2L)) log(n/(k+2Δ))
      − J₁(u,b)/L² + J₂(u,b)/L³ + O(L⁻⁴),
J_j(u,b) = ∫_b^u (log v)^j/(2v−u) dv.
```
One can replace b by 1 in the two correction terms without changing the asymptotic error. In particular, uniformly for 2≤k≤x/L³,
```
H_n = S_n + (1/(2L)) log(n/(k+2Δ))
      − π²/(24L²) + ζ(3)/(8L³) + O(L⁻⁴).
```
The exact prefix is necessary for this conclusion; the displayed formula does not replace individual nearby primes by a local density or cover the actual cliff step.

## Why the split works

Retain S_n verbatim from the exact CRT hazard. On the rest of the active prime interval replace the logarithmic summand by 1/(2q−n), with a total error O(1/Δ) even summing over all integers. The changed endpoint q=n+1 and the possible entrant q=n+3 cost O(1/x). The positive decreasing function 1/(2t−n) on [x+Δ,n] has supremum and total variation O(1/Δ). Partial summation using the [quantitative PNT of Fiori–Kadiri–Swidinsky](https://arxiv.org/abs/2206.12557v2) therefore replaces the rest by
```
∫_b^u dv / [(2v−u)(L+log v)]
```
with error O(1/Δ + (x/Δ) exp(−c√L)), where a<c. Expand the reciprocal logarithm through order L⁻³. The remainder stays O(L⁻⁴) because every (log v)^j/(2v−u) with j≥1 is bounded by (v−1)^(j−1)/2 for 1≤v≤u≤2 (use its continuous endpoint interpretation). The leading integral is exactly the logarithm displayed above. The same bound shows that adding [1,b] back to the two correction integrals is exponentially small. Finally for s=k/x one has J₁(2,1)−J₁(2−s,1)=O(s log(2/s)), by subtracting denominators, and J₂(2,1)−J₂(2−s,1)=O(s). These errors are small enough in the announced edge range.

## Evaluating the third-order constant

The second-order integral is J₁(2,1)=(1/2)∫₀¹ log(1+y)/y dy=π²/24. The next is J₂(2,1)=(1/2)∫₀¹ log²(1+y)/y dy. For completeness put ℓ=log 2 and substitute z=(1+y)⁻¹. The unhalved integral becomes
```
ℓ³/3 + ∫_(1/2)^1 log²(z)/(1−z) dz
 = ℓ³/3 + 2ζ(3) − ℓ³ − 2ℓ Li₂(1/2) − 2Li₃(1/2).
```
Here the full 0–1 integral is 2ζ(3) by termwise integration, and the missing part is obtained by differentiating −log²(z)log(1−z)−2log(z)Li₂(z)+2Li₃(z). The usual dilogarithm reflection and Landen identities follow by differentiation and evaluation at zero. Together they verify, also by differentiation,
```
Li₃(t)+Li₃(1−t)+Li₃(−t/(1−t))
= ζ(3)+ζ(2)log(1−t)−(log t)log²(1−t)/2+log³(1−t)/6.
```
The constant is fixed at t=0. Substituting t=1/2 and Li₃(−1)=−3ζ(3)/4 yields Li₃(1/2)=7ζ(3)/8−ζ(2)ℓ/2+ℓ³/6, while Li₂(1/2)=(ζ(2)−ℓ²)/2. The integral is ζ(3)/4, hence J₂(2,1)=ζ(3)/8.

**Finite check.** With a=0.4 and k=2, a direct sieve to 2^20 gives exact-product hazards 0.6887852 and 0.6672480 at x=2^16 and 2^18. The split expression retaining lower endpoint b in both corrections gives 0.6890985 and 0.6673558. The nearby-prime sums differ sharply (0.6312812 and 0.6125673), as they should. These are checks of a deterministic cap-density model, not of actual consecutive-prime probabilities or Gilbreath's conjecture.
