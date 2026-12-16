# Staggered overlap pools recover the interior, but can lose the Gilbreath wall

Work with nonnegative finite tapes, using the fold Da_i=|a_(i+1)−a_i|. This is an exact information claim about the fold, not a construction on consecutive prime gaps.

## Pool at two widths

Let m_i=min(a_i,a_(i+1)), with N entries indexed from zero. From the mass–variation identity, a block mass, its fold mass, and the sum of its two endpoints give twice the corresponding interval sum of m. Write S_k(i) for a length-k window sum in m. If all sliding windows of lengths k and k+1 are available (N≥k+1), then
```
m_i     = S_(k+1)(i) − S_k(i+1),
m_(i+k) = S_(k+1)(i) − S_k(i).
```
This recovers indices 0,…,N−k−1 and k,…,N−1. If a middle gap remains, every reported window includes all of it, so exactly its total is also known. Hence the real/rational kernel dimension is max(0,2k−N−1), generated integrally by adjacent unit transfers inside the gap. In particular N≥2k−1 is the exact recovery threshold away from degenerate nonnegative fibers. This is a path version of keeping [overlapping arcs named](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/research/weil-gilbreath-overlapping-arc-reports-exact-tariff.md), not the cyclic wheel's transport objective.

## What two fold layers control

Put n_i=min((Da)_i,(Da)_(i+1)). At an interior site j,
```
a_j ≤ max(m_(j−1),m_j)+n_(j−1).
```
Indeed if a_j is no larger than either neighbor, or lies between the neighbors, the max term already equals a_j. If it exceeds both, the max term is the larger neighbor and the second term is exactly the remaining drop. Summing gives
```
Σ interior a_j ≤ 2Σm_i − m_0 − m_(N−1) + Σn_i.
```
The coefficients 2 and 1 cannot be lowered: an isolated adjacent pair of equal positive entries uses the first coefficient only, and one isolated positive entry uses the second only (both motifs are embedded away from the endpoints). In particular if both overlap banks vanish, the only possible support is at the two endpoints (with the obvious adjacent-endpoint constraint on the shortest tape). This is a two-layer flatness criterion for the actual integer values supplied, not a modular flatness assumption and not the [one-fold mixing result](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/research/gilbreath-sharp-one-third-hole-fold-overlap-20261214.md).

## The unresolved bit is oriented

Even **all** overlap banks over **all** off-wall folds, plus all total masses, unordered endpoint pairs and entry parities, do not determine whether the next anchored wall value is 1. Use off-wall half-tapes (3,1,…,1) and (1,…,1,3), then attach the wall 1 to their doubled tapes. At depth zero all overlap entries equal 1; at positive depth the off-wall tape is one endpoint spike of height 2 and zeros (until the single-entry row), so every subsequent overlap is zero. Off-wall total masses and unordered endpoints agree at every depth; even the half-tape parities match. The next wall values are |1−6|=5 and |1−2|=1. One directed endpoint bit (whether the left of the unordered pair exceeds 1 in half-tape units) resolves this particular ambiguity. The counterexample uses abstract tapes only: it does not assert that either case occurs at the prime-2 wall.
