# Weighted round robin: the sharp pairing budget for exact collision recovery

The [uniform round-robin bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6b2c610ab8238bc94ec45aaaa910f12b57972f06/marked-matching-walk/pair-pool-overlap-and-round-robin-score-recovery.md) recovers the full collision score by summing perfect-pair summaries of the same word. Unequal masses force a specific change: **no reweighting of perfect matchings alone works**, but allowing singleton bins gives an optimum with a closed formula.

Let q≥3 labels have positive masses p_i with sum 1. A bank member means a partition into pairs and singles, hence a matching M. Its full-word centered collision summary is B_M; the all-singleton score is B. Take a probability mixture over matchings. Ask to recover B from the averaged summary by a single scalar, for every word. Define p_* as the total mass of the largest-mass odd subset of cardinality ≥3; it is 1 for odd q, and 1−p_min for even q. The largest possible mean number of paired bins per member is
```
(q−1)c*,  c* = min(1/[1+(q−2)p_max], 1/[2p_*]).
```
At that optimum the exact pointwise identity is E_M B_M=(1−c*)B. The bank average is over summaries of the **same** word, not independent words or rotating observations.

## Reduction to edge marginals

Write A_M for ordinary conditional expectation onto functions constant on each of M's bins, including constants. For i≠j, A_M(i,j) is p_j/(p_i+p_j) if ij∈M, zero otherwise. Hence the requirement E A_M=(1−c)I+c 1p^T is equivalent to
```
Pr(ij in M) = c(p_i+p_j)   for every i≠j.
```
The diagonal then follows from row sums. Subtracting 1p^T gives the centered kernel identity, which gives the score identity for words of every length. Conversely the score identity for length two gives the kernel identity. The total desired edge marginal is c(q−1), proving the stated mean once feasible c is maximized.

The incident sum at i is c(1+(q−2)p_i), which cannot exceed 1. For an odd set S of size ≥3, its internal edge sum is c(|S|−1)p(S), which cannot exceed (|S|−1)/2. These inequalities suffice by [Edmonds's matching polytope theorem](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p125_A1b.pdf#page=1): the prescribed vector is nonnegative and lies in the convex hull of matching incidence vectors exactly when these degree and odd-set inequalities hold. Thus the extremal vertices and odd sets give the displayed closed formula. Equality in a degree constraint forces that vertex to be paired in every used bank. Equality in an odd-set constraint forces every bank to pair all but one vertex internally in that odd set.

If every bank is a perfect matching, all vertex marginals must sum to 1. The prescribed sums cannot all be 1 for nonuniform p. Even signed coefficients on perfect matchings do not repair this: each vertex then has the same signed marginal, the sum of those coefficients, while c(1+(q−2)p_i) still varies. In the uniform even case both bounds give c=q/[2(q−1)], and an ordinary one-factorization works. When q is uniform odd, c=1/2 and every used bank has a single unpaired label.

## A tetrahedron where the triangle, not a vertex, is the obstruction

Use p=(1,3,3,3)/10. The largest degree gives c≤5/8, but the triangle of three heavy labels yields c≤5/9. At equality choose one heavy edge uniformly; include the complementary heavy–light edge with conditional probability 2/3. Heavy–heavy marginals are 1/3, heavy–light marginals 2/9, giving exact recovery B=(9/4) E B_M. The average 5/3 pair bins is optimal even though each individual vertex cap would allow more. This is a literal odd-cycle obstruction inside the four-label selector geometry, not an obstruction to general unstructured pooling or to recovering the word from raw joint labels.
