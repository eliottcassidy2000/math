# Sharp stability of the real cap veto: a Sperner bound on every cone

[Shannon's binomial construction](https://github.com/eliottcassidy2000/math/blob/8bb218b3c4b21f9297601d13d68c4ef773ff0ff5/research/shannon-gilbreath-near-cap-binomial-instability.md) is not just best in the positive Newton chart. It is globally sharp. For any depth-n adjacent-absolute-difference cone with base in [0,M], apex X and n≥1,
```
max over base sites x of min(x,M−x)
    ≤ binom(n−1,floor((n−1)/2)) · (M−X).
```
This is a quantitative version of the [exact full-cone cap veto](https://github.com/eliottcassidy2000/math/blob/57541ac7215326b926a893e9b6622d48340fb0d0/research/shannon-gilbreath-cap-extreme-full-cone-certificate.md). The proof marks the larger parent at each step but does not require that the marked path stay on one edge or that any absolute-value sign pattern be prescribed.

## Reverse propagation of the losses

Write q(x)=min(x,M−x). If z=|x−y| then q(x)≤q(y)+q(z), by passing to distances from zero on the circle of circumference M. From the apex, at every reverse step k=0,…,n−1 choose the larger parent (the marked parent). Write ℓ_k for the other parent's value, and ℓ_n=M minus the final marked base value. The identity larger minus smaller = current value gives
```
M−X = ℓ_0 + … + ℓ_n.
```
In the new row the bound for the marked parent is the remaining sum Σ_(r>k) ℓ_r, and the bound for the other parent is ℓ_k. To bound the other q-values on either side, work outward from these two adjacent anchors: each step adds the corresponding q in the old row. This uses only the circle triangle inequality.

Do this on the right side of the marked path; the left follows by reflection. Index sites on the right by distance j from the outer right boundary, so j=0 is the outermost. Write h_k=0 if the new marked parent is the left parent and h_k=1 otherwise. The right side has R_k=# zeros among h_0,…,h_(k−1) sites before step k. On h_k=0 a new site is gained, and the new array is the old suffix sums plus ℓ_k throughout its range. On h_k=1 the width is unchanged, and one adds Σ_(r>k)ℓ_r throughout its range instead. This also describes the empty-width cases. Every coefficient of each ℓ_r is nonnegative and largest at j=0 on that side.

## The antichain of copies of one loss

Fix r, allowing r=n for the final marked deficit. Let k_0<…<k_(s−1) be the indices k<r with h_k=1. These are the steps before r at which a new contribution of ℓ_r enters on the right without gaining a site. At k_j this is an all-ones addition on the R_(k_j) existing sites, unless R_(k_j)=0, in which case the contribution is zero. After n−1−k_j further suffix summations, its contribution at j=0 is
```
binom(R_(k_j)−1+n−1−k_j, R_(k_j)−1)
   = binom(n−2−j, R_(k_j)−1).
```
There is no future clipping: the widths do not decrease and this contribution's support in the outer-boundary coordinates does not expand under suffix summation. The identity is the usual iterated Pascal sum. If r<n and h_r=0, the new sibling injects an additional all-ones block of length R_r+1, giving binom(n−1−s,R_r). There are no other injections.

Realize these coefficients as disjoint families of subsets of [n−1]. For the j-th early contribution, exclude the first j ground elements, include element j+1, and choose R_(k_j)−1 of the remaining n−2−j elements. For the final contribution, when present, exclude the first s and choose R_r among the rest. Earlier families require an element excluded by every later family, so no earlier set is contained in a later one. Conversely later sets have cardinality at least as large, since R_k is nondecreasing, so they cannot be contained in an earlier distinct set. Within each family cardinality is fixed. Thus these families together form an antichain. Sperner's theorem gives the central-binomial upper bound for the entire coefficient of ℓ_r, including the case with no final injection. At the marked base site q≤ℓ_n directly. Summing coefficients against the nonnegative losses proves the inequality.

## Sharpness and scope

For n≥2, Shannon's one-coefficient Newton board has a base entry M/2 and apex deficit exactly M/[2 binom(n−1,floor((n−1)/2))]. Thus it attains equality even against a maximally nonextreme input. For n=1 use the base (M,M/2). On integer boards the theorem implies that any interior integer base value forces deficit at least the reciprocal of the central coefficient, and integrality then forces at least one unit. It does not exclude actual prime gap patterns below the cap, nor prove the leading Gilbreath wall.

Archive transfers: [the first-hit cone](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) motivates keeping a named path rather than just the apex; [Newton precision](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) supplies the sharp example; and the [atlas's marked seam principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests keeping the high/low relation when changing frames. The stability constant comes from an antichain, not the unsigned row sum of Pascal's triangle.
