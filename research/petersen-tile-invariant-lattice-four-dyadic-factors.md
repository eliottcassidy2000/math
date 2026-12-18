# Four dyadic factors in the Petersen tile-lattice comparison

The [Petersen crossing-tile graph](https://github.com/eliottcassidy2000/math/blob/95b9f40e61ec3e00cc49d8fb94007bd64a0a0b61/research/petersen-checkerboard-tile-graph-is-second-line-k6.md) is L(K6), and in the balanced chart a repair reads x_i+x_j on its two named tiles. Apply a transposition of two of the six auxiliary labels and restrict to invariant tile weights. The resulting 11-dimensional lattice calculation isolates the effect of keeping the integral orbit basis versus normalizing its real metric. This is inspired by the explicitly conjugation-invariant lattice and doubled complex-pair contributions in Proposition 2.6 of the [Lichtenbaum preprint](https://hexagonmath.org/pdf/2612.03275v1); it neither proves nor uses the special-value formula.

Let B be the unsigned incidence map from 15 tile weights to 60 named repair sums. Then BᵀB=8I+A, where A is the adjacency of L(K6). Let P have columns the sums of the tile-coordinate unit vectors in each orbit of the transposition. There are seven fixed tiles (the transposed pair itself and six edges avoiding both swapped labels) and four two-tile orbits. Thus PᵀP=diag(1^7,2^4), and the integral orbit basis is not orthonormal.

On the full tile space the adjacency eigenvalues are 8,2,−2. For an elementary derivation use the vertex-to-edge matrix U on K6: UᵀU=4I+J and UUᵀ=A+2I. The all-ones line is fixed; in the five-dimensional contrast space on the six labels, four dimensions are fixed by a transposition. Since U is injective and equivariant, the fixed multiplicity for eigenvalue 2 is four. The fixed total dimension is eleven, so the remaining fixed multiplicity, at −2, is six. In an orthonormal basis of the fixed subspace the repair Gram determinant is therefore 16·10^4·6^6.

In the integral orbit basis it is instead
```
det(Pᵀ Bᵀ B P) = 2^4 · 16 · 10^4 · 6^6.
```
Indeed if Q=P(PᵀP)^(−1/2), then Q has orthonormal columns, so the change of Gram determinant is exactly det(PᵀP)=2^4. Equivalently the covolume ratio is 2². Its source is the four exchanged tile pairs, not another numerical eigenvalue or a change in rank.

There is a distinct factor from the codomain. For integral repair reports lying in the rational image, connectedness forces all tile weights to have the same fractional part up to sign, and an odd cycle forces that part to be 0 or 1/2. The all-half vector is invariant and gives integral reports. Hence the image of the invariant *integral* tile lattice still has index two in its saturation in the named integer repair lattice. This index of two is independent of the four pair-normalization factors. Comparing real determinants alone, or simply quotienting the labels, merges two different operations.

A reusable coefficient check: for a weighted graph chart, keep the original repair rows, including their full orbit multiplicities. First report the fixed-space Gram spectrum, then det(PᵀP), and separately the saturation index. This is a finite analogue of disciplined regulator bookkeeping, not an identification of the tile lattice with motivic cohomology.
