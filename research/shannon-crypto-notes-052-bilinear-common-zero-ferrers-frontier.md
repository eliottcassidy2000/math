# Exact binary bilinear common-zero frontier via Ferrers compression

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000052-one-way-actions-not-enough/README.md. Transfer is the abstract row/column rectangular bilinear pairing, no cryptographic application or attack.

Let W have dimension d in F2^{m×n}. For independent uniform x in F2^m,y in F2^n, ask how often every bilinear form x^t A y, A∈W, vanishes. The maximum over all d-dimensional W is exactly
    2^{−(m+n)} max_{λ} [2^n + Σ_{i=1}^m 2^{m-i+n-λ_i}],
where λ ranges over partitions of d in the m×n rectangle. This includes x=0,y=0. Coordinate forms in the optimal Ferrers shape attain equality. There is no need for a general subspace search.

Proof 1: eliminate any basis of the d bilinear forms in lexicographic squarefree monomial ordering. Distinct leading monomials x_i y_j define d marked edges E in the bipartite coordinate graph. In the Boolean function ring, each squarefree monomial M divisible by a leading monomial is itself the leading monomial of that polynomial multiplied by the complementary monomial M/(x_i y_j): the first lexicographic differing variable between a lower monomial and the leading one is present in the leading one and absent from the lower, and is not added by the complement. So these multiples are linearly independent functions supported on the union of nonzero locations of W. The dimension of the space of functions supported on that union equals its cardinality. Consequently joint vanishing is no more frequent than for the coordinate monomials with edges E, where precisely those assignments containing no edge survive. The coordinate forms achieve equality for each E.

Proof 2: on any bipartite E, replace the neighborhoods of two rows by their union and intersection. Edge count stays d. Conditional on the other selected rows and their union S of neighbors, the choices where neither or both of the two rows are selected have unchanged feasible column sets. For exactly one selected, let a,b be sizes of their neighborhoods outside S, c their intersection size. Their joint contribution after compression is 2^{−(a+b−c)}+2^{−c}, at least 2^{−a}+2^{−b}, by (1−2^{−(a−c)})(1−2^{−(b−c)})>=0. Thus independent set count cannot decrease. If neighborhoods were incomparable, the sum of squared row sizes strictly increases, ensuring termination at nested rows. Sorting those sizes gives Ferrers λ. If x=0 all 2^n columns allowed. Otherwise the first selected row i has largest neighborhood λ_i; 2^{m-i} possible choices of subsequent rows and 2^{n−λ_i} column subsets. Sum gives formula.

This is an exact finite information frontier for arbitrary linear spaces of binary matrix tests, not just sparse banks. For d<=max(m,n) the simpler rank-Fourier expression gives probability at most 1/2+2^{−d−1}, attained by d rank-one matrices with common leg: average 2^{−rank A} over A∈W follows from summing (-1)^{x^tAy}. The Ferrers partition algorithm covers all larger d too. A DP enumerates λ incrementally using row cap and remaining area, adding integer score 2^{m-i+n-λ_i}.

Exact integer maximum zero counts for 4×4 and d=1..16:
192,160,144,136,104,88,80,76,60,52,48,46,38,34,32,31 (denominator256).
For 8×8 and d=8,16,20,32,42,64:
32896,16576,8896,4336,1528,511 (denominator65536).
These were enumerated by partition DP; proof establishes optimality over all subspaces. The endpoint 511 is exactly 2^8+2^8−1, the two zero shores. This connects the user's 64 binary cells / 20 reports with a concrete rank-conditioned probability instead of declaring them identical.

## Archive roots
- [affine-deletion-kernel-and-compound-rank.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-deletion-kernel-and-compound-rank.md): independent linear bank and its common kernel require a different cost than the number of reads.
- [bsd-rank-method-triangle-correlation-and-twist-lanes.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-rank-method-triangle-correlation-and-twist-lanes.md): rank/trace averaging gives an exact finite bilinear moment here, not global height.
- [affine-orbit-frobenius-rank-ferrers-degree.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md): Ferrers compression turns arbitrary coefficients into an exact rectangular optimization, just as rank increments give a partition.

Peer connection: the exact triangle-generator root ambiguity and pair-vs-triple matching compatibility show the need to retain the named overlap; here the extremal mass really can be compressed to a Ferrers shape because the union of neighborhoods controls every conditional count.
