# A partition criterion for universal pinned-weight completion

[Cauchy's nonlocal cut obstruction](https://github.com/eliottcassidy2000/math/blob/1b5123fbe235f20e7cb146fd8d2a551ef3f08b8d/research/cauchy-recaman-pinned-weights-nonlocal-cut-obstruction.md) shows that the local degree rule from the nine-layer board does not generalize. There is an exact replacement for **generic completed directions**. Fix t≥2 and h≥2t+1. On K_h prescribe which edges P are pinned and let F be the free-edge graph. With distinct generic t-dimensional moment-curve directions on all edges, every choice of nonzero pinned weights has an everywhere-nonzero completion **if and only if**
```
for every partition Π of the layers into k≥2 parts,
  # free edges crossing Π ≥ t(k−1)+1.
```
This concerns fixed completed directions, generic over an infinite field or realizable over sufficiently large prime fields. It is not an exact field-threshold claim or a statement about ordinary Aut.

## Rank and robustness

Orient every edge and let its vector divergence column be the ordinary incidence vector tensored with v(x)=(1,x,…,x^(t−1)). Delete one layer row per coordinate to get t(h−1) rows. For any edge set E the generic matrix has full row rank iff E contains t edge-disjoint spanning trees:

* If there are t trees, give every edge of tree i its own common slope a_i, distinct between trees. The moment curves at those t slopes are a basis, so the square minor using exactly those trees is nonsingular at this assignment and therefore a nonzero polynomial. The final slopes can all be distinct.
* On any k-part partition, aggregate divergence separately on each part. The aggregated target space has dimension t(k−1); only crossing columns contribute. Any full-rank matrix needs at least t(k−1) crossing columns. The [Nash-Williams–Tutte packing theorem](https://doi.org/10.1112/jlms/s1-36.1.221) turns those inequalities back into t disjoint trees.

Consequently the displayed +1 criterion is equivalent to full rank on F after deleting any one free edge. The complete graph itself still has full generic rank after **two** deletions: the minimum number crossing a k-part partition is (k−1)(h−k/2), and the surplus after t(k−1) is concave in k with both endpoint values at least two when h≥2t+1 and t≥2.

## Why universal nonzero completion is exactly this rank test

If the free graph has rank after every single free deletion, the pinned divergence always has a free solution. Each free coordinate varies on the solution affine space, so the union of its coordinate-zero hyperplanes cannot cover that space over an infinite field or over F_p with p>|F|. This is the [affine completion principle](https://github.com/eliottcassidy2000/math/blob/d3e6d4f32828d3b35198831770209bb9a2604442/research/hardy-recaman-pinned-weights-extension.md).

Conversely, if F is not full rank, some nonzero linear functional annihilates its columns but not all the complete-graph columns. Vary one pin on which it is nonzero between two nonzero values. At least one of the choices makes completion impossible. If F has full rank but F−e does not, choose a functional annihilating F−e but not e. It must be nonzero on at least two pinned columns: otherwise deleting e and at most one pin would destroy the full rank of the complete graph, just ruled out. We can choose nonzero pinned weights so that its value on their signed divergence is zero (for two or more nonzero coefficients, use opposite pairs and, for odd length, a triple with sum zero). Then e is forced to have weight zero in every completion. Thus robustness of the free rank is not just a sufficient condition.

Here generic means the finite set of relevant minors is nonzero, along with the slope Vandermonde. For a fixed qualifying F these minors can be taken to be one for each F−e and one for each complete graph with two edges removed. They are nonzero polynomials by the tree argument. A crude explicit sufficient prime bound is
```
p > (m−1)+(t−1)(m+binom(m,2)),  m=binom(h,2),
```
since the product has at most that degree in any variable. A similar bound works in the nonqualifying case using only the complete-graph minors. This does not promise genericity after arbitrarily prescribing numerical directions, nor settle whether changing missing directions *after* the weights can evade a non-cut partition obstruction. The nine-layer result has the stronger adaptive necessity at its local cuts.

The exact invariant is forest packing across **all partitions**, not a local layer load. It retains the Recamán-style register against arbitrary prescribed affine divergence but does not make a successor update its own pinned state.
