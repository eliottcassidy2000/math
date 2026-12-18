# The fixed-parity safety threshold is the limsup growth rate of Pascal gaps

The [fixed-parity, independent-mark criterion](https://github.com/eliottcassidy2000/math/blob/7aece1971a0c3f58ab03fff506435a2214bd450d/research/gilbreath-cap-three-fixed-parity-random-marks-exact-series-criterion.md) reduces positive infinite safety to summability of θ^k_N, where k_N is one plus the most recent nonzero wall parity index. This gives a precise inverse construction: **every critical extreme density in [0,1] is possible**, including either outcome at any interior threshold. No prime tapes are assumed here.

Let j_i be the increasing locations of the ones of the wall parity tape c, and assume infinitely many ones. Put Δ_i=j_(i+1)−j_i, and
```
γ = limsup_i (log Δ_i)/(j_i+1),      θ_c=exp(−γ).
```
Zero and infinity are allowed for γ. Then infinite safety has positive probability for θ<θ_c and zero probability for θ>θ_c (in the model with independent marks and 0<θ<1). At θ=θ_c in (0,1), the exact decision is series convergence, and is not determined by γ. For a tape with only finitely many ones and at least one, the final plateau gives zero safety for every positive extreme density.

## Threshold proof

The series from the criterion is Σ_i Δ_i θ^(j_i+1), up to a finite prefix. Below θ_c, eventually its terms are bounded by exp(−δ(j_i+1)) for some δ>0. Since j_i≥i−1, the tail converges. Above θ_c, infinitely many terms exceed exp(δ(j_i+1)) for some δ>0, so they do not tend to zero. The extreme cases follow by the same strict inequalities.

## Construct both endpoint behaviors at a chosen interior threshold

Fix γ>0 and a starting position j_1≥1. Define the gaps recursively:
```
Δ_i=max(1,floor(exp(γ(j_i+1))/i^p)),     j_(i+1)=j_i+Δ_i.
```
Here p is a fixed positive real, not a prime. The correction p log i/(j_i+1) tends to zero since j_i≥i; rounding is negligible. Thus the chosen limsup is exactly γ. At θ_c the term is i^(−p)+O(exp(−γ(j_i+1))). Choosing p>1 or 0<p≤1 gives convergence or divergence. For θ_c=1 use consecutive ones; for θ_c=0 use gaps ceil(exp((j_i+1)^2)). Pascal inversion over F₂ converts each freely constructed wall tape to one input parity tape. As no prime input is asserted, these are exact examples for the fixed-parity model only.

The overlap of the bad extreme windows matters in proving the original probabilistic criterion; the elementary plateau threshold is valid after that dependence has been dealt with. It provides no independence assumption for actual prime marks.
