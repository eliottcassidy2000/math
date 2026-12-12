# Repeated-port pair gauges are governed by the incidence components

Complete the component-cover prescription of [Hadamard's pendant calibration theorem](https://github.com/eliottcassidy2000/math/blob/feafee1e6dacb6f26dfa6f8e3973de76bc63b623/05-knowledge/results/hadamard_parallel_seam_minimal_pendant_calibration_20261212.md) for **one isolated parallel bundle** with repeated terminals allowed. Make the bipartite incidence graph G on actual left and right ports, with an edge whenever at least one seam connects those ports. Ignore duplicates and isolated ports. Let G have k connected components and let j be the number of those components with a matching of size two.

The nontrivial reciprocal pair-factor components are indexed by:
* every unordered pair of distinct incidence components;
* each repeated component that has a matching of size two.

Thus their number is exactly binom(k,2)+j. The minimum number of pendant tags required to pin all pair-factor components is **k−1 if j<k, and k if j=k** (for a nonempty bundle). A tag can be placed on either side at an eligible port. This is an exact algebraic calibration count; it gives sufficient physical tags for full-pencil recovery, not a necessary count if one cares only about some higher coefficients rather than all pair factors.

## Pair equations as two-edge matching moves

A pair equation comes from a matching of two disjoint incidence edges. Its factor vertices record the two left endpoints and the two right endpoints. Replacing one edge by another sharing one of its endpoints, while keeping disjointness from the other edge, changes at most one factor vertex; the two equations are therefore in the same component. Also the two perfect matchings of a four-cycle give the same pair-factor equation, so they can be identified immediately.

The multiset of incidence components occupied by the two edges is invariant on this factor graph (the left and right endpoints of each edge occupy the same incidence component). For two distinct incidence components this is the only obstruction to connectedness: slide one edge along its connected line graph while holding the other, which remains disjoint, then slide the other.

For two disjoint edges within one connected incidence component, first prove connectedness on a spanning tree by adding leaves. Suppose the new edge is leaf–v and is paired with an old edge f. If an old edge incident with v avoids f, slide the new edge onto it. Otherwise v was an old leaf at w and f is incident with w: in a bipartite graph f has only one endpoint in the neighbor side of v. If the old tree is a star centered at w, all new matchings involve the new edge and their old edges slide directly around w. Otherwise some old neighbor x of w other than v leads farther into the tree. Slide f to w–x, then to an edge from x farther from w, and now slide the new edge to v–w. These moves preserve disjointness and reach an old matching. A tree with no two-edge matching is a star, so this also handles the initial transition from rank one. Leaf induction proves the tree assertion.

Now add the nontree edges one by one. If a newly added edge u–v is matched with old f, an old edge incident with u or v avoiding f again suffices. If none exists, the two old neighbors must be the opposite endpoints of f, respectively, since the old graph is already spanning and connected. Then the new edge and f are one matching of a four-cycle and the other matching uses only old edges. They give the very same pair-factor equation. This proves connectedness within each listed multiset and excludes other components.

## Optimal algebraic tags

A tag at a port of component i anchors every gauge for (i,h), h≠i, by pairing any incident seam with an edge of h. In a component with a two-edge matching choose a marked port on such a matching; its tag also anchors (i,i). A diagonal gauge forces a tag somewhere in its own incidence component. For the off-diagonal gauges a set of tagged components must cover every pair, so can omit at most one component, and that one must have no diagonal gauge. This gives the claimed minimum. The distinct-terminal case has k=m and j=0, recovering m−1. With one connected repeated-port incidence graph containing a matching of size two, one eligible tag pins the entire formal gauge.

The qualification about full-pencil necessity matters: in a two-by-two complete incidence bundle the only nontrivial higher coefficients already use just two seams, so its one reciprocal factor gauge does not impede reconstruction of the full pencil from ordinary pair reads. The tag fixes the separate factors, a different task.
