# Circle circuits and exact short-set rank for two Hasse blocks

This extends the residual interpolation step of the [square-rank staircase](https://github.com/eliottcassidy2000/math/blob/77b64a2f3035910a10883ac6ce34f7c8173333ea/research/witt-square-rank-staircase-separated-field.md), using the [subfield circles](https://github.com/eliottcassidy2000/math/blob/4517be7f9e4e377aae329df49b178fe3501027f9/research/witt-saturated-common-factors-are-disjoint-subfield-circles.md) as the obstructions to evaluation rather than as factors of a polynomial. No field-separation hypothesis is needed.

Let a,b be nonnegative, D=a+b, m=min(a,b), and evaluate sections of O(a,b) at the marked sites (x,x^Q) with x in P¹(F_(Q²)). The same result applies to any affine puncture. For any set S of at most D+m+1 marked sites, the evaluation rank is |S| unless there is a circle C with at least D+2 sites of S. If there is such a circle, it is unique and the rank is
```
|S| − (|S ∩ C| − (D+1)).
```
A circle is a projective image of P¹(F_Q), with its graph under Q-Frobenius. In particular the only circuits (minimal dependent sets) in this size range are D+2 sites of a circle. The range is vacuous for circuits when m=0.

## Proof

Fix a target x in S. A covering factor of bidegree (1,0) or (0,1) removes any single other marked site without removing x. A factor of bidegree (1,1) removes any three other marked sites whose circle avoids x: the three sites determine a unique circle, since a projectivity sending them to 0,1,infinity sends the second coordinates by its Q-conjugate, and the unique type-(1,1) curve through the resulting three sites is the diagonal. Indeed a reducible type-(1,1) divisor can contain at most two such sites, because both projections are injective.

Transform x to infinity via a projectivity, and the circles through x become the affine F_Q lines of F_(Q²) regarded as a plane over F_Q. Thus a triple's circle avoids x exactly when the corresponding triple in the affine plane is noncollinear. Write t=|S|−1. If t≤D, single-site factors suffice. Otherwise let k=t−D, so k≤m. It suffices to pack k pairwise disjoint noncollinear triples: the remaining t−3k=D−2k sites fit into a−k first-coordinate factors and b−k second-coordinate factors.

Suppose no circle through x contains D+2 sites of S. Each affine line then contains at most D of the t points. Use the affine rank-three matroid on these points (vectors (1,u,v)) and the [Edmonds matroid partition theorem](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p67.pdf), in its mixed-matroid form for k copies of the affine matroid plus a uniform matroid of rank t−3k. The rank condition for a subset A is |A|≤k r(A)+min(|A|,t−3k). For rank three this is automatic; for a rank-two subset it follows from |A|≤D=t−k; for a singleton it follows from k≥1; and the empty subset is automatic. Here t≥3k follows from k≤m≤D/2. The partition therefore exists, and all k affine independent sets have three sites since all capacities sum to t. Multiplying the corresponding factors isolates the target. If no rich circle exists this gives full row independence.

Two distinct circles meet at most twice, so two rich circles would have at least 2D+2 marked sites in their union, more than D+m+1. If one rich circle C exists, the isolation argument still works at every target outside C. Therefore any row relation is supported entirely on S∩C. Restricting O(a,b) to C gives O(D) on P¹, and the restriction is onto: in coordinates taking C to the diagonal, products of the two sets of binary monomials cover every monomial of degree D. Distinct points on P¹ have evaluation rank min(D+1,|S∩C|) on binary degree-D forms. This proves the claimed rank and circuit classification.

## Symmetric dual weights and scope

In the square a=b=d, rank is now determined on up to 3d+1 marked sites, not just the first 2d+1 independent sites needed inside the staircase. For the dual of the full graph code, or its affine version, the r-th generalized Hamming weight is 2d+1+r for 1≤r≤min(d,Q−2d): a shorter support cannot carry r independent relations by the rank formula, and a circle with 2d+1+r sites attains the weight. Every minimizer in this range is supported on one circle. In the affine chart an entire circle is available as a nonzero norm fiber. For example, when Q=9 and d=2, the first two dual weights are 6 and 7, and all dependencies on at most 7 sites are accounted for by circles.

For the symmetric setting the evaluation square is the usual split-coordinate description of an [elliptic quadric evaluation code](https://www.lix.polytechnique.fr/~alain.couvreur/doc_rech/wcc2011_Couvreur_Duursma.pdf). The assertion here is a short-support rank formula in that local model (also for unequal degrees after base change), not a global comparison or a statement about integer lifting between primes.
