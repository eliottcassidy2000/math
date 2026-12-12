# All-arity, all-power log-heap optimum

A split replaces one mass by exactly ℓ≥2 positive submasses. Start with one unit mass and stop with n≡1 mod (ℓ−1) pieces. At each frontier of k pieces charge k^(r−2) times the sum of the r-th powers, for fixed r>1. The optimum, both for real masses and for n equal rows refined into integers, is
```
C_(ℓ,r) log n + O_(ℓ,r)(1),
C_(ℓ,r) = (ℓ−1)^(r−2)(1−ℓ^(1−r)) / ((r−1)(log ℓ)^r).
```
This counts an ℓ-way split as one stage. It extends [the binary logarithmic heap](https://github.com/eliottcassidy2000/math/blob/a59ea86b012d328a7451ba1b197242db8c142aa8/05-knowledge/results/euclid_pascal_split_log_heap_additive_optimum_20261212.md) and [the binary all-power estimate](https://github.com/eliottcassidy2000/math/commit/7b1299b912ab738125dd74639f782c9200aa7fa6).

## Sharp entropy per power loss

For probabilities p_i, write H=−sum p_i log p_i and Δ=1−sum p_i^r. The ratio H^r/Δ attains its maximum at the uniform distribution, yielding K^r=(log ℓ)^r/(1−ℓ^(1−r)). To see this, put s=r−1. The ratio Δ/H is an average of g(A_i)=(1−exp(−s A_i))/A_i weighted by p_i A_i, with A_i=−log p_i. The function g is decreasing. Transfer a tiny mass from a largest positive coordinate q to a smallest positive coordinate p, with logs B≤A. The sign of the derivative of H^r/Δ is the sign of
```
Δ/H − (exp(−sB)−exp(−sA))/(A−B).
```
Since p is the minimum, the average is at least g(A). The secant is at most g(A) by concavity of 1−exp(−s x) and vanishing at zero, strictly for 0<B<A. Hence there is no interior nonuniform maximum. A boundary point of positive entropy cannot maximize: give a zero coordinate mass ε removed from a positive coordinate, which gains ε log(1/ε)+O(ε) in H at O(ε) cost in Δ. Near a point mass the ratio tends to zero since H=O(ε log(1/ε)) and Δ is comparable to ε for fixed r>1. Compactness proves the assertion, including zero limits.

## Lower bound

Write k_j=1+(ℓ−1)j and W_j=sum_(i≤j) k_i^(r−2), starting at i=0. If a split from frontier j reduces S_r by δ_j, total charged cost telescopes to W_last S_r(last)+sum_j W_j δ_j. It gains entropy at most K δ_j^(1/r). Put V=sum over splits W_j^(−1/(r−1)); Hölder gives cost ≥ y+H_final^r/(K^r V^(r−1)), y=W_last S_r(last). By Jensen H_final≥−log S_r(last)/(r−1). Summing the critical weights yields
```
log W_last = (r−1)log n+O(1),
V = [((ℓ−1)(r−1))^(1/(r−1))/(ℓ−1)] log n + O(1).
```
Indeed W_j=k_j^(r−1)/((ℓ−1)(r−1))+O(1+k_j^(r−2)), making the remainder in the summand for V summable for every fixed r>1. By convexity use the tangent to t^r at t=log n then substitute H_final≥log n−log(y)/(r−1)−O(1). The leading term is C_(ℓ,r) log n, and the remaining y−O(1)log y is bounded below. This proves the additive lower bound.

## Upper bound and rounding

Start at heap label a=1/(ℓ−1). Give label x mass log((x+1)/x)/log ℓ, with children ℓx,ℓx+1,...,ℓx+ℓ−1. The logs telescope, and the first node has mass one. Split in increasing label order. At k pieces the frontier consists of the k indices x=k/(ℓ−1),x+1,...,ℓx−1. Comparison with the integral of y^(−r) gives charged cost per stage
```
(ℓ−1)^(r−1)(1−ℓ^(1−r)) / ((r−1)(log ℓ)^r k) + O_(ℓ,r)(k^-2).
```
Summing k on its progression gives the coefficient claimed and O(1) error.

For integer rows take a frontier K comparable to a sufficiently small fixed fraction of n, K≡1 mod (ℓ−1), where all leaf masses exceed 1/n. For each such leaf use a surplus target (n m_i−1)/(ℓ−1), then floor cumulative sums in physical order. Their grand sum is an integer. Each resulting block is positive and 1 mod (ℓ−1), and every earlier contiguous block is off by less than ℓ−1 rows. At stage k≤K the original heap maximum mass is O_ℓ(1/k); the rounded maximum is as well. The power mean-value bound gives difference of charged costs O_(ℓ,r)(1/n) per stage: sum of mass errors is O_ℓ(k/n), multiplied by O(k^(−(r−1))) from the derivative and by k^(r−2) from the stage weight. Thus accumulated rounding costs O(1). Finish by splitting off ℓ−1 singletons from any nonsingleton block. The largest block size at K was bounded, so all remaining normalized stage charges are O(1/n). This finishes the integer construction.
