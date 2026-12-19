# A sharp switch for capped, thinned occupancy moments (Erdős #422)

The [unthinned cap theorem](https://github.com/eliottcassidy2000/each-problem/blob/288436e7b31230e1c40317aad37e879d06da6cdf/erdos-422/sharp-occupancy-cap-both-moment-bounds.md) handles Poisson mean two; the [uncapped thinning theorem](https://github.com/eliottcassidy2000/math/blob/fad94c47592c354fd26c80e12f480dfd410a7899/research/heraclitus-erdos422-sharp-thinned-occupancy-moment-interval.md) handles arbitrary means 0≤λ≤2. Here is the exact interval when both the mean and the cap vary. This is an extremal theorem for **assumed** factorial moments, not a proof of those moments or of permanent omissions in Hofstadter Q.

Let m≥3, d=m−1, 0<λ≤2, and let the nonnegative integer count X satisfy X≤K and E[(X)_j]=λ^j through j=m. Write S_j=Σ_(i=0)^j(−λ)^i/i! and keep B_j from the uncapped theorem. A law exists iff K≥d+ceil(λ). One endpoint of the possible P(X=0) interval is B_m (lower for odd m, upper for even m). The other is lower for odd d and upper for even d:
```
S_d − (−1)^d λ^(d+1)/(K d!)
    if λ≤1, or if λ>1 and K≤K*;

B_d − (−1)^d Δ/[K (d−2)! d(d+1)]
    if λ>1 and K≥K*,

K* = d+1+(λ−1)+1/(λ−1),
Δ = λ^(d−1)((λ−1)^2+1).
```
Both endpoints are attained. For λ=0 only the point mass at zero exists. At λ=2 the switch occurs at d+3, recovering the earlier cap formula; at λ approaching 1 from above the switch moves out without bound. At λ=3/2, m=5, it is K*=7.5: K=6,7 uses the first correction; K≥8 uses the second.

## Proof and extremizers

The nonnegative quantity E[(K−X)(X)_d]=(K−d−λ)λ^d gives the necessary cap (K<d already contradicts the d-th moment). The same-parity extremizer from the uncapped theorem fits at that cap: its support goes through m for λ≤1 and through m+1 for λ>1.

For the off-parity endpoint, start with a signed degree-d quadrature matching moments through d. Use the Taylor_d law if the roots of the certificate are R={1,…,d}, or the adjusted polynomial G_d from the uncapped theorem if the roots are R={1,…,d−2,d,d+1}. Let S={0}∪R and L(x)=∏_(i∈S)(x−i). If the missing next factorial moment is Δ₀, put mass Δ₀/L(K) at K and correct each weight at i∈S by subtracting Δ₀/((K−i)L'(i)). Lagrange interpolation preserves moments through d; the expected L increases from zero by Δ₀, so the next moment is now correct. The first defect is λ^(d+1), the second is Δ. On capped positive integer sites the certificate P_d(x)(1−x/K), with P_d(0)=1 and roots R, keeps the appropriate sign; its expectation gives the formula above. Indeed xP_d vanishes on S, and its expected change is Δ₀ times the leading coefficient of P_d. The constructed law is supported on the equality sites, so it suffices to prove positivity.

**λ≤1.** At K=d+1 the Taylor construction is the nonnegative Taylor_(d+1) law. For higher K, positive-sign subtractions only decrease in magnitude; corrections of opposite sign add to a nonnegative baseline. Hence the first branch is always feasible.

**λ>1, second branch.** For i=d+1 the weight after the correction is nonnegative exactly at K≥K*. The derivative L'(d+1) times the original weight is (λ−1)λ^(d−1). At i=d the correction adds mass; at i≤d−2 with k=d−i odd it also adds mass. For k even the largest needed increment K−i is at most two: the required ratio is λ^(k−1)((λ−1)^2+1)/[C_k(k−2)!k(k+1)], with C_k the positive coefficient factor of the uncapped G_d. At k=2 use C₂≥1/3; at k=4 use C₄≥1/5, obtained by differentiating C₄, whose derivative is (λ−2)(2λ²−5λ+10)/20. At k≥6 use C_k≥e^(−2)−64/7!>0.12 (with 0.12 replaceable by 3/25) and note the factorial dominates 2^k from k=6 onward. Since K*≥d+3, these lower sites impose no earlier switch.

**λ>1, first branch.** The signed Taylor law's negative weight at i=d−1 is repaired exactly when K≤K*. At K=K* both constructions agree as signed measures, also if K* is nonintegral: each excluded site (d−1 or d+1) has zero weight in both, and their common support and first d moments give uniqueness by interpolation. Thus every addition at a site with L'(i)<0 remains sufficient as K decreases from K*. At subtracted sites it suffices to verify the smallest allowed cap K=d+2. For k=d−i even the sign there is that of S_k−λ^(k+1)/[(k+2)k!]. For k=0 this is 1−λ/2≥0; for k=2 it decreases to zero at λ=2. At k=4 use S₄≥e^(−2) when λ≤7/4, which exceeds (7/4)^5/144; for λ≥7/4 use S₄ increasing there and S₄(7/4)>2/9≥λ^5/144. At even k≥6, S_k≥e^(−2)>2^7/(8·6!), and the correction decreases with k. This proves nonnegativity across the first branch. Convex mixtures give every intermediate zero mass.

The crossover arises from two alternative supports dropping different labels; merely multiplying the old certificate by a cap cannot handle the whole range of retention rates. A cap on observed visits at a finite stop is not a proven cap on eventual visits in Erdős #422.
