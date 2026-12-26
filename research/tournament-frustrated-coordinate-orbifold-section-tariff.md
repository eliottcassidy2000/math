# The frustrated coordinate tariff for graph splittings and cubical homotopy sections

2026-12-26. Refines the [non-split tournament graph orbifold extension](https://github.com/eliottcassidy2000/each-problem/commit/7215c403c1230ce3a040cf22adc5bfdf4a0503fa). Distinguish splitting a fundamental group extension from a section of a higher-dimensional homotopy quotient.

Write G=S_n acting on the tournament orientation cube X=[−1,1]^m, m=binom(n,2), by signed permutations of the unordered pairs. Write X_d for its cubical d-skeleton. For H<=G define
```
f(H)= number of unordered pairs {i,j} for which some h in H
      preserves {i,j} and exchanges its two endpoints.
```
Call these coordinates frustrated. This is a union of H-orbits of unordered pairs.

**Fixed-face criterion.** X_d has an H-fixed point iff d>=f(H). Indeed, a reversing pair-stabilizer makes its coordinate equal to its negative at any fixed point, hence zero. All frustrated coordinates must be interior coordinates of the minimal face containing the fixed point. Conversely choose a sign at one pair of each nonfrustrated orbit and transport it by H: the pair stabilizers cannot reverse, so this is well-defined. Set the frustrated coordinates to zero. The resulting point is fixed and lies in a face of dimension exactly f(H).

## 1. Exact classification of the subgroups over which the graph extension splits

Restrict the universal-tree extension of X_1 to H. It splits iff X_1 has an H-fixed point: a finite lifted complement fixes a point of the universal tree by taking the center of a finite orbit hull; conversely at a chosen lift of an H-fixed point the unique lifts fixing it compose, giving a complement. By the criterion this means f(H)<=1.

There are exactly two types:
- H has odd order (including the trivial group). No pair can have a reversing stabilizer, since an element exchanging endpoints has even order; conversely an even-order H contains an involution that swaps at least one vertex pair, so f(H)>=1.
- H=C2×K for an actual transposition on a specified pair, acting independently of an odd-order subgroup K of S_(n−2) on its complement. To see necessity when f(H)=1, the unique frustrated pair is invariant under H. The action embeds H into S_2×S_(n−2). The projection K on the latter vertices is odd-order: if some projected permutation has even order, there is an element of K of order two, and a lift in H that exchanges one of the projected transposed pairs, another frustrated coordinate. The H kernel onto K has order two because H is even and the only possible kernel is S_2. Therefore H contains the full transposition factor and equals its direct product with K. Conversely, such a product frustrates precisely the named pair, so fixes a suitable edge midpoint.

This gives all finite subgroups of S_n admitting a finite complement in the graph extension, not just the original no-splitting statement for S_n, n>=3. The source graph subdivision at midpoints does not alter the criterion.

## 2. An obstruction to homotopy sections even after the graph kernel disappears

Let the binary expansion of n be n=sum_(r in J) 2^r and set
```
F(n)=sum_(r in J) binom(2^r,2).
```
For every d<F(n), the Borel projection
```
EG ×_G X_d  -->  BG
```
has no homotopy section. At powers of two n the threshold is exact: no proper skeleton admits a section, although for d>=2 the fundamental group of the homotopy quotient is already S_n (the 2-skeleton of a contractible cube is simply connected). The full cube admits its constant-center equivariant section.

**Proof.** Partition labels into the indicated binary blocks. On each block of size 2^r, use the regular translation action of F_2^r, and let E be the product of these elementary abelian 2-groups acting independently on their blocks. Any pair inside a block is exchanged by its difference translation. No pair between distinct blocks can be exchanged. Thus f(E)=F(n). The fixed-face criterion gives X_d^E empty if d<F(n).

A homotopy section for G would pull back to one for E, so H^*(BE;F_2) would inject into H^*(EE×_E X_d;F_2) via the projection. This is impossible by the elementary cohomological annihilator argument, included here rather than assuming a fixed-point theorem. H^*(BE;F_2) is the polynomial ring on the nonzero rank of E in degree one. Let P be the product of all its nonzero degree-one linear forms. It is nonzero, and restricts to zero on every proper subgroup of the elementary abelian group (some nonzero character vanishes on that subgroup). Barycentrically subdivide the finite complex X_d into an E-CW complex whose cell stabilizers fix their cells pointwise. Every stabilizer is proper since X_d^E is empty. On each associated relative equivariant cell cohomology H^*(BH;F_2) shifted by cell dimension, multiplication by P is zero. The finite skeletal filtration and its exact sequences then make multiplication by P nilpotent on the total equivariant cohomology: for example P^(d+1) kills it. In particular the pullback of that nonzero class from BE is zero. This contradicts the injection a section would provide.

For n a power of two the one binary block gives F(n)=m. For arbitrary n this is a lower bound (not claimed sharp globally). The same threshold is exact on restriction to E: when d>=F(n), the fixed point gives a section. It is also the exact fixed-point threshold for a Sylow 2-subgroup P_2 of S_n: choose the standard product of binary-tree Sylow groups on these blocks, containing the above difference translations; no cross-block pair can be exchanged. Every odd p-subgroup already fixes a vertex. Local sections on Sylow groups do not by themselves prove a global G-section, and no global upper bound below m is claimed for non-powers of two.

This illustrates a higher-dimensional obstruction invisible to the fundamental group: filling 2-faces can kill all graph loops, but an equivariant section may nevertheless force quadratically many interior coordinates. It is distinct from genus of the simple quotient graph and from its unweighted adjacency.

## Archive connections

- [Non-split graph extension and full-cube contraction](https://github.com/eliottcassidy2000/each-problem/commit/7215c403c1230ce3a040cf22adc5bfdf4a0503fa) is the initial graph case.
- [Even refinement tournament orientation retraction](https://github.com/eliottcassidy2000/math/blob/2ef336a84d496e5f1250702fa461a0099599f538/research/ramanujan-tournament-orientation-refinement-retraction-and-hypergraph-archive.md): the same literal pair-stabilizer reversal criterion prevents an equivariant binary edge retraction. Here the reversal requires an interior coordinate and can obstruct a Borel section even after fundamental group repair.
- [Golden geodesic local inverse and orientation tags](https://github.com/eliottcassidy2000/math/blob/2ef336a84d496e5f1250702fa461a0099599f538/research/golden-geodesic-exact-local-inverse-symmetry-and-orientation-tags.md) separates the oriented odd-order group and a larger unoriented stabilizer; our graph splitting classification names the only extra involutory edge carrier.
- [All cube-face orbits](https://github.com/eliottcassidy2000/each-problem/commit/fa0855bfe370f88bbf2c77e611bb7def5e37c44f) counts actual signed cubical strata, not the same as simple adjacency or an equivariant section.

No claim about a Collatz/Gilbreath resolution or an intrinsic projective surface follows.
