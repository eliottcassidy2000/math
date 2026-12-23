# Five-layer rank-three Keller chambers: directional zero peeling closes 68 more

Ordered session 094. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000094-sponge-quantum-indifferentiable/README.md). Independent planar algebra.

Session 093 settled 106 of 560 connected trace-positive rank-three five-layer chambers by a binary grading. We now close a further 68 charts in all possible coordinate orientations, leaving **386 necessary chambers and 536 named second-degree cases**. In particular no case survives if the sole possible horizontal nonlinear layer is the lowest layer. This is not an unrestricted planar Jacobian proof.

## Directional flags and exact zero peeling

A normalized Keller map is id+Σ H_i with five ordered shifts. Highest field H_5 has det zero (its doubled shift is an isolated largest value). Homogeneity and det zero imply its two polynomials are proportional; conjugate linearly so H_5 is vertical. Let j∈{1,2,3,4} be the highest layer with nonzero horizontal coordinate. Layers above j are all vertical. If no such j, the map is triangular.

Maintain the following proved flags for each layer: VERTICAL (first component zero), XONLY (first component depends only on x), SHEAR (vertical with second component depending only on x). Maintain known zero determinant terms: traces, self-determinants and polarized pairs. Initialize all vertical/vertical pairs, including self, to zero. Repeatedly:
* A bucket with one remaining term forces that term zero.
* VERTICAL implies XONLY. A VERTICAL layer with zero trace is SHEAR.
* SHEAR implies VERTICAL and zero trace.
* XONLY plus zero trace and zero self-determinant implies VERTICAL: writing first component P(x), trace gives second y-derivative −P', and determinant equals −P'^2, hence P'=0 and homogeneity gives P=0.
* Every pair of vertical layers, or a SHEAR paired with XONLY, has zero polarized determinant.
* Zero polarized determinant with a SHEAR forces the other layer XONLY, since the bracket is ±P'(x)∂_y of its first component.
* If layer j is XONLY and crosses a vertical layer with zero polarization, that vertical layer is SHEAR, because the first component of H_j is nonzero and the bracket equals its nonzero x-derivative times the vertical layer's y-derivative.

If H_j becomes VERTICAL, that named case is impossible. If every layer becomes XONLY, the entire map is triangular, hence an automorphism by determinant one and normalization.

For all remaining buckets delete known zero terms. The binary grading lemma of session 093 still applies if weights agree on the remaining terms of each bucket, as deleting identically zero terms changes no Keller identity. The zero-weight submap has at most four layers and is invertible.

## Arithmetic shortcut

The rank-three relation space has two-dimensional nullspace. If shifts a_5 and a_j are proportional as linear functions on this space, say a_5/a_j=p/q reduced positive integers, then gcd(a_5+1,a_j+1) divides p−q. When p−q≤15, the coordinate-degree gcd theorem proves invertibility. This is a chartwise test, not an assumption that any of the two parameters is bounded.

## Exact count

Start with the 454 rank-three charts lacking binary grading in 093. For each of the four named highest horizontal indices, apply proportionality, zero peeling, then remaining-bucket binary weights in that order.

| highest horizontal j | degree gcd | zero peeling | binary after peeling | unresolved |
|---:|---:|---:|---:|---:|
|1|56|391|7|0|
|2|63|359|6|26|
|3|60|259|5|130|
|4|49|24|1|380|
|total|228|1033|19|536|

68 charts have no unresolved j; 386 have at least one. Counts are from exact integer/rational operations, no degree sampling.

### Reproducible census specification

Use the 093 canonical row-space enumeration to produce the 454 charts. For each, take two independent integer null vectors by assigning each free coordinate the LCM of pivots and solving pivot coordinates. Bucket every trace expression and unordered pair by its two integer evaluations. This gives the complete collision partition. For every j, proportionality is the vanishing of the 2×2 determinant of the two named evaluated vectors, and p−q is the primitive difference of their entries on any nonzero coordinate. Otherwise apply the listed monotone closure rules to their least fixed point. Test the 30 nonconstant binary weight choices on the undeleted terms. This algorithm uses at most 20 terms per chart and four named cases. Stop when no flags/terms change; every change is permanent.

The hosted JavaScript integer implementation returned the table above; a separate variant checking binary weights before peeling finds 882 successful cases among the non-ratio cases, all included in either the peel or final binary categories. Zero peeling is logically monotone, so this cross-check cannot introduce new cases after the fact.

## Connections

This is a Ferrers-style forced closure of named cells, rather than a count-only degree test. The old Rule90 boundary peeling and square-sum node/edge transition explain why the named highest horizontal index matters. The prior binary tournament XOR grading becomes more powerful when one subtracts identically silent terms; that is also the lesson of the peer's conference missing-support rank recovery. The exact remaining challenge is rank-three j=2,3,4, not all five-layer maps indiscriminately.
