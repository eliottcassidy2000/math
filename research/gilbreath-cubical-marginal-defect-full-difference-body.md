# Cubical marginal reports: the decision already forbids the full difference body

**PROVED, fixed marginal fold, equal weights.** In the four-pin square fold the minimum finite-group alphabet has leading lower bound `7/12`, not merely the unrestricted tetrahedron floor `49/108`. The upper bound `39/64` stays in force. Even a decision-only report cannot improve the leading constant of injective packing *after this specific fold*. This does not rule out better reports which do not factor through the fold.

## Cube and forbidden differences

Put a nonnegative integer mass on each vertex of the binary d-cube, with total mass at most N. Read the total S and the d one-coordinate marginals A_i (mass on the i-th 1-face). The image is exactly
`P_N = {(S,A): 0<=S<=N, 0<=A_i<=S}` on integer points: for a target, use S unit masses and let the i-th label bit be 1 on the first A_i units. The empty state and single-vertex states give exactly its corner rays `A_i in {0,S}` for all i. Therefore the fold preserves the support-at-most-one bit and forgets higher joint marginals; opposite diagonal supports of a square already collide within the no class.

Let K=P_1−P_1 with P_1 now real. At height z>=0 its i-th horizontal interval is [z−1,1]. This follows by subtracting a point of height 1−z from a point of height 1, with independent horizontal coordinates in the two boxes; all smaller heights give nested intervals. Reflect for z<0.

The set of nonzero yes/no differences contains **every** nonzero integer point of (N−1)K. To realize a candidate (z,a) with z>=0, take the yes point at height s=N−z and choose its i-th coordinate to be 0 for a_i>=0, or s for a_i<0. Adding (z,a) gives a legal point at height N. If some a_i>0, that new coordinate lies strictly between 0 and N by a_i<=N−1; if a_i<0, the new coordinate lies strictly between 0 and N by a_i>=z−(N−1). If a=0, then z>0, and choosing one yes coordinate equal to s gives an interior coordinate at the top because 1<=s<N. The top must be no. Reflection handles negative z. Conversely all forbidden differences lie in NK. The one-unit shrink is real: at z=N, the four-pin vector (N,0,0) is a difference of heights N and 0 with both points necessarily yes.

## Consequences

Any finite abelian group linear report on the quotient coordinates has a kernel lattice L of index equal to the size of its image on the ambient integer lattice. It must miss (N−1)K except at zero. Equivalently the translated interiors of (N−1)K/2 are disjoint, because K is centrally symmetric. Thus the index is at least
`
  (N−1)^(d+1) vol(K)/2^(d+1)
    = (N−1)^(d+1) (2−2^(−d))/(d+1).
`
Here vol(K)=2 integral_0^1 (2−z)^d dz. For the number of residues actually used on P_N, injectivity on P_(N−1) directly gives the separate bound sum_(s=1)^N s^d. **The volume bound is on ambient clock order, not on the number of used residues.**

More precisely, the unrestricted finite abelian clock order **within the fixed fold** is asymptotic to `Delta(K) N^(d+1)`, the same infimum of lattice covolumes as for injective packing. The lower bound follows from the shrink. For the upper bound take an interior-avoiding lattice within epsilon of the critical determinant, dilate it by 1+epsilon to make it disjoint from the closed body away from zero, then round the entries of its basis scaled by N. The rescaled rounded lattices avoid K for large N: only a finite bounded list of integer basis coefficients can land in K, uniformly near an invertible basis. Let epsilon decrease after the limsup. The limit argument is stated for general finite abelian clocks, not a cyclic realization of every near-critical lattice.

For d=2 the cover interval for the leading clock constant of the square fold is now [7/12,39/64], of width 5/192. The right endpoint is the existing odd-cyclic basis. The ambient-order lower bound is universal for every finite clock that factors through this fold, noisy coding not assumed.

## Inheritance and scope

- [Littlewood's projected square and odd cyclic 39/64 construction](https://github.com/eliottcassidy2000/math/blob/dcf92eed4ec6da330a80750d3cb3090aace0c44b/research/littlewood-gilbreath-four-pin-square-pyramid-report.md).
- [Tao's cube-marginal finite product-cap witness](https://github.com/eliottcassidy2000/abstract-structures/blob/1fcfad54aba17649d41ac68b7f94d13abd4397e2/abstract-concepts/gilbreath-multiface-all-thresholds-moment-dimension.md).
- [Heraclitus's comparison among fixed injective one-direction folds](https://github.com/eliottcassidy2000/math/blob/e00211173359b2d51ebe49686448b729b77fca41/research/heraclitus-gilbreath-four-pin-sparse-face-square-pyramid.md).

Hostile replay: enumerate P_N one layer at a time, classify corners, and insert every signed cross-class difference into a set. For d=1,...,4 and N=1,...,10, loop z=0,...,N−1 and each a_i from z−(N−1) to N−1; discard zero and require set membership. This checked 1,277,874 differences. A fixed equal-weight wheel-phase report is not a bound for actual consecutive prime gaps.
