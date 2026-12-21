# Mass-50 rectangle: the residual 650 graph has no odd cut below five

This is conditional on the existence of a degree-57 diameter-two Moore graph **and** on mass-50 equality on the +7 side. It does not assert that either exists. Use [Lagrange's equality rectangle](https://github.com/eliottcassidy2000/math/blob/667d7b7ded178ac8c72de4b1cf31952cb0d0c0a0/research/lagrange-moore-positive-relation-mass-fifty-midpoint-obstruction.md) and [Riemann's permutation Gram identity](https://github.com/eliottcassidy2000/math/blob/2bb7f03df6ba7d61c240842a0815e5cf86aad5dd/research/riemann-moore-rectangle-two-covers-permutation-register.md). The new step is an integer rounding bound for cuts, with an exact two-edge signature.

There are two anticomplete Hoffman–Singleton shores, their common-neighbor grid R of size 50 by 50, and a residual induced 7-regular graph C on 650 vertices. An element of C sees exactly one grid point in each row and each column, so its neighborhood is a permutation matrix. Let B be the C-by-R incidence, A the adjacency on C, and L=7I−A. Every pair of distinct vertices in C has one common neighbor if nonadjacent and none if adjacent, with the common neighbor either in C or in R. Therefore

```
BB^T = J + 56I − A − A² = J + 15L − L².
```

## Exact cut variance and the rounding loss

For S⊆C put s=|S|, b=|∂S|, and let d_cross(v) be the number of opposite-shore neighbors of v in the cut of C. Set X=B^T 1_S − (s/50)·1_R. Each row and each column of the matrix X sums to zero. Since each vertex in C sees 50 grid points, and C has 650 vertices with 13 neighbors per grid point,
```
||X||² = 15 b − Σ_v d_cross(v)^2.
```
This is the polarized Gram identity applied to the cut indicator: its Laplacian quadratic form is b and L1_S has entries ±d_cross(v). Each uncentered grid count is integral. Write s=50q+r, 0≤r<50. The least squared deviation over 2,500 integers of mean q+r/50 is attained by using only q and q+1 (moving one unit from a count to a count at least two smaller strictly improves the sum). The minimum is r(50−r). Also Σ d_cross²≥2b. Thus
```
r(50−r) ≤ 15b − Σ_v d_cross(v)² ≤ 13b.
```

Consequences:
- Every component of C has size a multiple of 50 and contributes **exactly s/50** neighbors to every grid site. A size-50 component is necessarily another Hoffman–Singleton graph: the root and its first two levels already contain 1+7+42 distinct vertices.
- There is no cut of size 1 or 3. The degree sum gives b≡s (mod 2), so r is odd on those cuts and r(50−r)≥49>39.
- A cut of size 2 or 4 has r=0, since the least nonzero even-r product is 96>52. A cut of size 5 has r=1 or 49. These constraints concern edges of C, not edges of the full Moore graph.

In the profile with all components of size 50, their permutation neighborhoods give 13 parallel classes of disjoint permutation matrices. Permutations from distinct components agree in exactly one slot, because their unique common neighbor cannot lie in C. The rounding argument needs no such resolution.

## If a two-edge cut exists, its discrepancy is forced

Here s is a multiple of 50. Thus X is integral and balanced, and its positive and negative masses each are at most ||X||²/2≤13. Moreover
```
BX = (15L−L²)1_S = (8I+A)L1_S.
```
If the two cut edges share an endpoint, the entry of BX there is ±14: the endpoint has signed crossing degree ±2 and the two other endpoints have opposite sign and degree one. This contradicts the mass bound on an integral grid. Hence the two cut edges form a matching.

The two endpoints inside S have BX readings 7 each if nonadjacent, and 8 each if adjacent. In the adjacent case their permutation neighborhoods are disjoint, which would need positive mass ≥16. Thus they are nonadjacent, and similarly for the two outside endpoints. Each same-side pair of permutations must overlap once: it needs at least 14 positive (respectively negative) readings but the corresponding mass is at most 13. Distinct permutations here overlap at most once by girth.

Now if the positive overlap cell has value p≥1, the two permutation readings force at least 14−2p units of positive mass outside it, so the total squared positive mass is at least p²+14−2p=13+(p−1)². This lower bound is valid even if 14−2p is negative. The negative side costs at least 13 by the same argument. Since the exact cut variance is 26, equality holds everywhere: X has exactly thirteen +1 and thirteen −1 entries. Each signed half lies on the union of the two same-side endpoint permutations; within that pair the shared slot carries the common sign. Cross the endpoints of the two cut edges instead. Each of those two pairs is nonadjacent with no common neighbor in C (the only cut edges are the original matching and neither same-side pair is adjacent). Their common grid slots are both unmarked in X: a positive endpoint permutation contains no negative marks and a negative endpoint permutation contains no positive marks by equality in the bound. Finally row/column balance makes the 26 marks decompose as alternating cycles in the bipartite row/column graph.

This is an obstruction to thin residual attachments via parity, the signed seam, and its actual grid marks, not a depth-six lower bound for arbitrary positive ties. Compare [Euler's mass-57 two-resolution incidence model](https://github.com/eliottcassidy2000/math/blob/2c310dd92c2a0a70b5fb08f20ed2e0d7eb30f908/research/euler-moore-equality-plane-343-resolution.md): there each pair meets in one block directly, whereas on this side the pair-agreement matrix subtracts the exact distance-one and distance-two contribution of the residual graph.
