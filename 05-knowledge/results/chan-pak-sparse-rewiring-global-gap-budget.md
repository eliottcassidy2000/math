# Sparse tournament rewiring has one global logarithmic gap budget

Start from a linearly ordered transitive tournament and reverse at most s arcs. Let H be the resulting Hamiltonian-path count. After deleting all unmarked gaps not spanned by any backward arc, the **total** number G of remaining unmarked vertices satisfies
```
                           G ≤ log₂ H .
```
Consequently the worst-case number of backward arcs needed to cover every sufficiently large odd count through X is at least
```
                     (1−o(1)) log X / log log X .
```
This improves the coefficient 1/3 from the [separate-gap count](https://github.com/eliottcassidy2000/each-problem/commit/5fe32628d1ec45f28d23e2d568e88338209e83f1). The obstruction is still to sparse-rewiring constructions, not to arbitrary tournament realizations of Chan–Pak.

## Pack odd cycles with a two-layer interval cover

Mark endpoints of all backward arcs. For each backward arc v→u, u<v in the reference order, use its closed span [u,v]. Choose an inclusion-minimal subfamily of these intervals covering their union. It has overlap depth at most two: if three chosen intervals contain a point, no two can be nested by minimality. Sorting their left endpoints also sorts their right endpoints, and the middle interval is covered by the union of the outer two, a contradiction. Thus a greedy interval coloring splits this subfamily into two families of pairwise disjoint closed intervals. At least one family contains at least half of the G unmarked covered vertices, since the subfamily still covers every one.

For an interval in this disjoint family containing g unmarked vertices, each odd-size subset of those vertices forms an odd directed cycle: take the increasing path from u through the subset to v and close by the actual arc v→u. All path steps are forward, because all their edges have at least one unmarked endpoint. There are 2^(g−1) such cycles if g>0. Take either no cycle or any one such cycle independently in each interval. The choices give different vertex-disjoint directed odd-cycle collections. By the [Grinberg–Stanley odd-cycle expansion of the Hamilton-path count](https://arxiv.org/abs/2307.05569), a collection with c cycles contributes 2^c, with all coefficients nonnegative. Thus each interval with g>0 contributes a factor 1+2^g to this subsum, and intervals with g=0 contribute one. In particular H≥2^(Σ g)≥2^(G/2). Using closed, disjoint intervals ensures that their marked endpoints also do not collide.

Unspanned gaps can be deleted without changing H: each is a transitive ordered summand with all arrows from earlier positions to it and from it to later positions, and it has a unique internal Hamiltonian path. The same holds for the initial and final unmarked blocks. Thus every relevant input is encoded by its ordered diagram of marked endpoints and the lengths of its remaining interior gaps.

## Sharp total budget: splice touching intervals before forming the cycles

In fact **G≤log₂ H**, with sharp constant one. Choose a *minimum-cardinality* interval cover of the union, rather than merely an inclusion-minimal one. No two chosen intervals can have the same left endpoint or the same right endpoint, since one would contain the other. Whenever a chosen right endpoint is a chosen left endpoint, join the two intervals into a touching chain. These joins produce disjoint linear chains of intervals; different chains have disjoint marked endpoint sets even if their interiors overlap.

Assign each covered unmarked vertex to just one chosen span containing it, and hence to one chain. A chain with r backward edges gives a directed path backwards from its rightmost endpoint to its leftmost endpoint. Return forwards by using any subset of the unmarked vertices assigned to that chain, in increasing order. All return edges are forward if the subset is nonempty. If the subset is empty and r≥2, the direct forward arrow is also present: a reversed arrow between the two extremal endpoints would span the whole touching chain, allowing its r intervals to be replaced by one and contradicting minimum cardinality. If r=1 the direct arrow is absent, but a subset of size zero cannot give an odd cycle anyway.

For a chain assigned g>0 unmarked vertices, taking the subset parity that makes r+1 plus its size odd gives 2^(g−1) directed odd cycles. These use all the chain endpoints and no other marked vertices. Different chains use disjoint endpoints and disjoint assigned vertices, so now **all chains**, not just one color of interval cover, contribute independently in the odd-cycle expansion. This gives H≥∏_(g>0)(1+2^g)≥2^G. The factor one is sharp asymptotically: a single backward edge with G≥1 intervening vertices gives exactly 1+2^G paths by the same odd-cycle expansion, since there can be at most one nontrivial cycle. The compressed tournament therefore has at most 2s+log₂ H vertices after removing irrelevant gaps.

The coefficient-one rewiring bound from the two-color cover was also obtained [independently by Euler](https://github.com/eliottcassidy2000/math/commit/a306862d1e7e526a89de12640250c9dff0c86e19). The touching-chain refinement improves the finite gap budget itself and does not assume any further classified sparse Hamilton formulas.

## Counting weak compositions instead of paying per gap

For s≥1 the ordered arc diagrams on at most 2s marks number at most (2s+1)(s+1)(2es)^s, using the binomial bound on choosing at most s unordered endpoint pairs. There are at most 2s−1 gaps. Set L=floor(log₂ X). With H≤X their lengths form a nonnegative vector of total at most L, so there are at most
```
                        binom(L+2s−1, 2s−1)
```
choices after zero padding. Multiplying gives an explicit upper bound on the number of attainable counts, in addition to the no-reversal case. For fixed s this still has order O_s((log X)^(2s−1)).

For any fixed ε>0 and s≤(1−ε) log X/log log X, the diagram term has logarithm at most (1−ε+o(1)) log X. The gap term has logarithm O(s log(2+L/s))=o(log X), uniformly in that range. Therefore such a budget reaches only X^(1−ε+o(1)) counts through X, too few to cover all large odd targets. This proves the coefficient-one lower bound.

**Mechanism.** A minimal interval cover turns individually visible cycles into a product of independent witnesses. The additive bound is on the entire gap budget, not on each coordinate separately. This replaces a box count by a simplex count; its saving is in the growing-seam regime.
