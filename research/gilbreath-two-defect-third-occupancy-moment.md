# Three-phase Gilbreath collisions recover two-defect spacing

The [universal second moment](https://github.com/eliottcassidy2000/math/blob/5bdf4c42aabb26146ad4e5d72ae9b1c36392fd2a/research/gilbreath-periodic-zero-buckets-exact-occupancy-moments.md) of the zero buckets does not distinguish where two defects sit. The third factorial moment does: for two defects separated by the shorter cyclic distance ℓ, uniformly in 1≤ℓ≤(q−1)/2,
```
Σ_(x,k) binom(occupancy(x,k),3)
  = ℓ(q−ℓ)/2 + O(q^(3/2) log² q).
```
This measures macroscopic spacing (not the exact spacing at this error scale). The formula is for all q seeds and all q blocks and, as in the second-moment calculation, excludes the exceptional zero-drift *phase*, not its potentially exceptional seed. No distribution of actual primes is assumed.

## Exact cross-branch test

Use the [two-defect normal form](https://github.com/eliottcassidy2000/math/blob/7b0ea4a6c94be676545b38544ba3fb9dfda6fa3a/research/gilbreath-two-periodic-defects-exact-and-analytic.md). With the initial slope set to zero, the residue within block k is the value at j of
```
F0(j) = x + j(j−1)/2 + k(2ℓ−4j)     on I0 = [0,ℓ],
F1(j) = F0(j) − 2(j−ℓ)               on I1 = [ℓ+1,q−1].
```
Remove j*=ℓ/2 in F_q from the two intervals. Both quadratics have leading coefficient 1/2; each branch has at most two zeros, so no bucket has occupancy above four. Given two distinct zeros i,i' in the same branch, their differing nonzero drifts determine a unique seed and block for which that quadratic is (j−i)(j−i')/2. A third ordinary phase j in the opposite branch lies in that bucket exactly when
```
(i−j)(i'−j) =  4(j−ℓ)    if i,i' in I0,
(i−j)(i'−j) = −4(j−ℓ)    if i,i' in I1.
```
Thus for each lone phase the paired phases are related by an explicit modular inverse involution. The lone phase at j=ℓ contributes none (right side zero and both paired phases differ from it). Diagonal pairs are excluded.

## Estimate and exact adjacent case

For fixed lone j and nonzero right side A, the number of ordered pairs in its opposite interval I with (i−j)(i'−j)=A is |I|²/q+O(√q log² q), uniformly. Complete Fourier sums of the interval indicators on the graph y=A/x, using [Weil’s Kloosterman estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) and the O(log q) normalized Fourier ℓ¹ norm of an interval; removing zero drift changes the count by O(1). At most two diagonal solutions are removed before dividing by two. Sum over the choice of lone phase in both directions. With m_i=|I_i| after removal the main term is (m_0²m_1+m_1²m_0)/(2q), which differs from ℓ(q−ℓ)/2 by O(q). All triples are counted once, including each of the four triples formed by a four-phase bucket.

For ℓ=1 and q≥11 the count is exactly (q−5)/2. The early pair {0,1} meets one lone late phase, j=4. The lone early phase 1 contributes none, and lone phase 0 invokes i↦4/i among the late phases. Remove the unavailable phases 1 and 1/2 and their partners 4 and 8, then remove the two fixed phases ±2. This leaves (q−7)/2 unordered pairs plus the one from j=4.

Replay: the cross-branch formula agreed with a full seed-by-block occupancy scan for all 91 choices of (q,ℓ) with prime 5≤q≤37. At q=23, the count is 9 at ℓ=1 and 58 at ℓ=11. A four-phase bucket and a triple contribute different binomial weights; this result still does not determine the ordered lengths of clean block intervals.
