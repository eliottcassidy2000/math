# Eight Fano systems give the exact Heawood hexagon audit

[Heraclitus's integral saturation note](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) identifies the phases invisible to 28 integer hexagon readings. A different issue is the smallest nonzero vector of real readings, which controls wrong or missing hexagons. The real readout has distance exactly four. Its seven-dimensional syndrome has an eight-vertex model.

## The 28 reads are the edges of K8

Use the nonzero elements 1,…,7 of F₂³ as points, with lines precisely the triples with XOR zero. The Heawood hexagons are the 28 other triples. The following eight rows are Steiner triple systems on the same seven labels, each sharing no line with the original Fano system:
```
124 136 157 237 256 345 467
124 137 156 235 267 346 457
125 136 147 234 267 357 456
125 137 146 236 247 345 567
126 134 157 235 247 367 456
126 135 147 237 245 346 567
127 134 156 236 245 357 467
127 135 146 234 256 367 457
```
Each row covers each point-pair once. Each noncollinear triple occurs in exactly two rows; every two rows meet in exactly one triple. All three facts were independently checked by exact enumeration from the displayed table. Make the eight rows vertices and their intersections (the 28 hexagons) edges.

The pair-sum factorization of the Heawood read matrix is M=BP, with P real-invertible and B taking a triangle's sum of point-pair weights. Summing the seven reads on any row of the table gives the sum of all 21 pair weights. Thus all eight vertex totals coincide. Conversely these seven equations have rank seven: the unsigned incidence matrix A of K8 satisfies AAᵀ=6I+J and its restriction to zero-sum vertex directions is full rank. Since B has rank 21 by the previous proof, the equations cut out exactly im M.

For one erroneous read its syndrome is the vector of eight vertex totals, centered by subtracting their average. Up to the unknown error magnitude, its direction is e_i+e_j−1/4·1. The 28 directions have common squared norm 3/2 and off-diagonal inner products ±1/2, so the normalized lines are equiangular with absolute inner product 1/3. In particular one real-valued erroneous hexagon can be located and corrected directly, with unknown sign and magnitude. This is a different invariant from the Smith entries governing fractional edge phases.

## Distance four, with all minimal failure supports classified

If the common vertex total is nonzero, every vertex must be covered. At least four support edges are needed, and equality is a perfect matching with one common nonzero weight. If the common vertex total is zero, every vertex in the support graph has degree at least two. At most four edges then gives a triangle or a four-cycle. A triangle cannot balance nonzero real edge weights; a four-cycle balances with alternating weights.

Both kinds occur because these vectors satisfy the seven defining equations. There are 105 matching supports and 210 four-cycle supports, with a one-dimensional read space on each. Thus every set of at most three erasures can be recovered, exactly those 315 four-sets are failing four-erasure patterns, one wrong read can be corrected, and two cannot be corrected uniformly. Over the rationals these same directions occur; multiplying by a suitable positive integer puts the corresponding original edge assignment in the integral lattice. The audit is purely finite geometry, not an estimate for any prime correlation.
