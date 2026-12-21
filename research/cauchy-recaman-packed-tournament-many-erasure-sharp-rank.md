# Packed tournament clocks: the sharp rank after many whole-matching erasures

For h ≥ 4 layers and 1 ≤ t ≤ h−2, let b = (h−1)(h−2)/2. In the matching-only model with group K = (F_p)^d, the largest generator rank resilient to every t lost matchings is **b−t**, provided that p > 4q² for some prime q ≥ h. This extends [Neményi's one-erasure calculation](https://github.com/eliottcassidy2000/math/blob/bd3b660d5d19f571ddec6b6fff338e3ed9a9d420/research/nemenyi-recaman-tournament-packed-layers-one-erasure.md) and [Riemann's exact small-prime tetrahedral case](https://github.com/eliottcassidy2000/math/blob/c58ec4d99c7968904399470d355db54490842c25/research/riemann-recaman-packed-layers-two-erasure-k4-exact.md). The field-size bound is sufficient, not sharp. The same labels give actual degree-decoded tournaments, with unchanged layers after any t deletions.

## The optimality test

Orient each unordered layer pair once and let U be the F_p cycle space of the complete layer graph. A shift on each edge is a linear map on edge chains; all maps T:U→K can be implemented (extend T linearly). Matching preservation along paths leaves a single root permutation commuting with the translations in the span of the surviving cycle shifts. If the span is proper L, there are [K:L] orbits of L and they can be permuted freely, yielding more permutations than the common translations. If the span is all of K, the centralizer consists of just common translations in the synchronized coordinates.

Deleting t edges leaves a connected graph, since every cut has at least h−1 edges. Its cycle space has dimension b−t, proving the upper bound. For a bank built on an incomplete connected layer graph, delete t chords of a fixed spanning tree if there are that many; its remaining rank is then no larger. If there are fewer chords, delete them all, leaving no generator.

For the complete layer graph, write q_D for projection onto the edges deleted. It is enough to find a t-dimensional V ⊂ U projecting onto F_p^D for every t-set D. Indeed take T to be the quotient by V. For every cycle subtract a member of V with matching coordinates on D. Its image is unchanged and its new support avoids D. This argument is stronger than merely checking erasures of disjoint layer pairs.

## A full Vandermonde bank of circulations

Choose h field elements a_i such that all unordered sums a_i+a_j (i≠j) are distinct. Put w_i = 1 / ∏_(j≠i)(a_i−a_j). Lagrange interpolation at the a_i, taking the coefficient of X^(h−1), gives Σ_i w_i a_i^s=0 for 0≤s≤h−2. For r=0,…,t−1 put the flow
\[
 f_r(i,j)=w_i w_j(a_i-a_j)(a_i+a_j)^r
\]
on the oriented edge i→j, interpreted antisymmetrically. Its divergence is zero: at i the summand after factoring w_i is w_j times a polynomial in a_j of degree r+1≤h−2, and the omitted term j=i is zero. On any set of t edges the evaluation matrix of the f_r is an invertible Vandermonde matrix with nonzero column scales. Therefore their span is the desired V. In particular, the t layers of redundancy use only t dimensions of cycle space; no bank can pay fewer. Here “layer of redundancy” means a linear dimension, not an additional tournament layer.

## Explicit prime bound and tournament readback

Use i=0,…,h−1 and the integers a_i=2qi+(i² mod q), with the residue in [0,q−1]. Equal unordered sums force both equal ordinary sums of indices and equal sums of residues, since the low part is less than 2q. Reducing mod q yields equal sums and sums of squares of the indices, hence equal products (q is odd), and therefore equal unordered pairs. All sums are less than 4q², so reducing mod p>4q² cannot create a collision. One may use the least prime q≥h.

Take a regular Cayley orientation in each layer and all edges forward between layers except the reversed matching on each pair. Degrees start with gaps |K|−2 in layer order. Restoring one matching to uniformly forward changes its earlier layer by +1 and later layer by −1; any particular consecutive gap decreases by at most one. Since |K|>t+2 here, the ordered degree intervals remain disjoint (each is a singleton in this regular construction). Thus every tournament automorphism respects the layers. The matching-only proof bounds it above by translations, and the Cayley orientations preserve those translations, proving equality. The theorem concerns the readout for a fixed board, not a lower bound against arbitrary additional intralayer constraints.

I checked 5,452 edge addresses and 10,382 divergence equations for the maximal banks through 32 layers, using the first primes satisfying the displayed bounds. Distinct addresses and nonzero scales certify all erased-edge minors simultaneously by the determinant formula.

The archive counterpart is the [shared Recamán/Chan–Pak ternary board](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_joint_ternary_followup_20261201/README.md): a board supports multiple named ternary receipts, but pooled path-count increments can interact. Here the named matching receipts instead admit simultaneous repair by a cycle correction, without treating raw arc counts as independent. This is a robust relative symmetry read, not an intrinsic reset or a halting reduction for ordinary finite Aut iteration.
