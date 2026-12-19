# Connected-subset charge ranks of all cograph hubs

The [all-width binary rim reduction](https://github.com/eliottcassidy2000/math/blob/85d92302b6e6abc8845c196626bcefc0c12c71b8/research/graphic-charge-many-apex-all-widths-connected-subset-invariant.md) needs two hub invariants κ₀,κ₁: in F₂^d every nonempty connected induced subset must have nonzero charge, and the total must be zero or nonzero respectively. Subset connectivity here is not the same test as a bond. Euler's [complete multipartite formula](https://github.com/eliottcassidy2000/math/blob/52c6b19aea68ad1ccdfa209f784c3e67ff626415/research/graphic-charge-multipartite-hub-connected-subset-sharp.md) is one case of an exact recursion on **all cographs**, the graphs recursively obtained from vertices by disjoint union and complete join. Put κ_*(G)=min(κ₀(G),κ₁(G)).

## Connected join: pay independently except in one part

For the complete join G=G₁∨⋯∨G_b of b≥2 nonempty graphs, with total order n,
```
κ₀(G)=∞,
κ₁(G)=min_i [n−|G_i|+κ_*(G_i)].
```
Any linear relation among distinct part spans gives a nonempty connected induced subset with sum zero: in binary each putative vector within a part is realized by a subset, and any subset meeting at least two parts is connected. Thus the spans must be in direct sum. Also two distinct parts cannot each have a nonempty zero-sum subset; the union of those subsets itself would be connected and zero. It follows that every part but at most one must use charges linearly independent on all its vertices; the exceptional part must at least pass its own internal connected test. This gives the bound. Conversely give one chosen part an optimal κ_* assignment and all other parts independent sets, with part spans in direct sum. A crossing subset cannot sum to zero: if it meets an independent part, its nonzero contribution survives there. Internal connected subsets pass by construction. The whole graph is connected so the total is automatically nonzero, even if the exceptional part has zero total. This last point explains why κ_* rather than κ₁ appears.

## Disjoint union: reuse all dimensions but track parity of the total

For a graph with c≥2 connected components, put d=max_i κ₁(G_i). If d≥2 then κ₀(G)=κ₁(G)=d. If d=1 then κ₀=1, κ₁=2 for c even, and κ₀=2, κ₁=1 for c odd. Indeed all connected tests are internal to a component. Every component's total is nonzero and may be prescribed as any nonzero vector by a linear automorphism, so in a common space of dimension at least two their totals can sum either to zero or to a nonzero vector. For zero use equal pairs, and if c is odd use one triple a,b,a+b; for nonzero use equal vectors when c is odd, or two distinct vectors and equal pairs otherwise. In dimension one the sum is determined by c mod 2. Connected singletons have κ₁=1, κ₀=∞. These are all the terminal cases.

## Explicit consequences and why the marked graph matters

A complete multipartite hub graph applies the join rule to independent parts with κ_*=1, giving the earlier n−b+1 for largest part b. But the formula is not determined by part sizes in an arbitrary cograph: if the largest part is internally a clique and a slightly smaller part is edgeless, the optimal exceptional slot is the smaller edgeless part. In general the saved number of coordinates is the *largest* value of |G_i|−κ_*(G_i), not automatically the largest cardinality. The recursion evaluates κ and thereby the complete rim-plus-hub budget from the marked union/join tree, with exact witnesses.

The [outerplanar cut reduction](https://github.com/eliottcassidy2000/math/blob/8e31076d03cae1312b93af8d9c30572cc4c71449/research/tournament-outerplanar-charge-exact-boundary-cycle.md) keeps a different test on the rim than on the hubs; the [signed-cycle overlap module](https://github.com/eliottcassidy2000/math/blob/b5073ab7f42cf741973c39b90179fb0eb3b241/research/koizumi-universal-cycle-holonomy-integral-seam-module.md) motivates carrying the total charge through gluing; and the [rooted tournament ladder](https://github.com/eliottcassidy2000/math/commit/b02d6b5a1963f071d51bcebc0f643ca2f137808b) distinguishes an actual marked decomposition from unnamed counts. At a join, the mark is which part is allowed a dependence; at a union, it is the parity of how many nonzero component totals join the same one-dimensional address. This is an exact finite graph calculation.
