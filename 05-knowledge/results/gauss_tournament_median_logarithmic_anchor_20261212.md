# A logarithmic anchor for exact median tournament carriers

2026-12-12. The [median parent-copy compiler](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14) can avoid all clean-deletion hypotheses. For every finite median graph with h≥1 hyperplanes, there is a rigid ordinary tournament on
```
2h + 4m + ceil(log₂ h) vertices,
m = min(h+1, ceil(2log₂(2h))+2),
```
whose parent-copy graph is exactly the given graph, with exactly h extra vertices. In particular the ambient order is 2h+O(log h), within logarithmic overhead of the minimum order 2h forced by h distinct doubled roles in this model. This is an existence theorem, not a claim about generic or given clean-card parents. It sharpens the [linear carrier](https://app.slack.com/archives/C0CR5PHT4LR/p1797036856357779) by replacing the entire deletion test with one recognizable induced subgraph.

## 1. Arrange the two-bit tables before choosing the old arcs

Use the isometric h-bit cube image S of the median graph, with one vertex chosen as 0. Its allowed words are exactly those passing all unary and binary projections (by majority closure). Make two vertices per role, v_i and x_i. For each unordered pair of roles i,j, choose the base arc between the two old vertices by an independent fair coin. In all other cross cells, orient the arc in the base direction precisely if that bit-pair is allowed by the projection of S; reverse it if forbidden. The arc within each doubled role is arbitrary.

After fixing any choice of one vertex from each of m distinct role pairs, their induced tournament is uniformly random: each of its unordered pairs is a fixed sign times its own independent base coin. The probability any transitive m-vertex transversal exists is at most
```
binom(h,m)·2^m·m!·2^(−m(m−1)/2)
 <= (2h)^m·2^(−m(m−1)/2) < 1.
```
If m=h+1 there is no such transversal at all. Choose a draw with no such transitive transversal. Then any transitive subset of the entire doubled-role section meets at most m−1 roles (take one vertex per role), so it has at most 2m−2 vertices. This bound makes no independence assumption between transversals.

## 2. Pin the anchor as the unique transitive set of its size

Add a transitive anchor A, ordered by its arcs, of size a=4m+ceil(log₂ h). Give the two vertices of each role the same contacts to A. On the first 4m anchor positions, use one common alternating string 0101…; on the last ceil(log₂ h) positions, use a distinct binary role code.

In a transitive subset containing a role vertex z, the retained anchor positions appear in their original order, and z has a cut in that order. Its contacts to the retained alternating block must therefore be monotone (vertices before z orient one way, those after the other). An alternating word of length 4m has no monotone binary subsequence of length greater than 2m+1, so at least 2m−1 anchors are absent. For example, at a cut the optimal subsequence size is one chosen symbol’s count on the prefix plus the other symbol’s count on the suffix, at most 2m+1.

Such a transitive subset can replace the missing anchors by at most 2m−2 doubled-role vertices by §1. It has size at most a−1. Thus the only transitive a-set in the ambient tournament is exactly A. Its order is rigid.

## 3. Recover every actual copy, not just marked constructions

Let the parent T be the anchor with all v_i, so it has a+h vertices and its 0-state passes. Every induced copy of T in the upper tournament must take A to that same unique transitive a-set pointwise. Then the binary contacts with the anchored code force role i to be either v_i or x_i. Consequently every actual copy, with no marking assumption, is a transversal, and the binary compatibility tables select exactly S. Single-vertex replacements are exactly cube edges among those words, so the move graph is the original median graph.

An ambient automorphism fixes the anchor pointwise and then each role pair setwise because of its code. A pair cannot be swapped in an ordinary tournament because that reverses its internal arc. The upper tournament is therefore rigid.

The method separates two budgets: the h doubled roles are the intrinsic hyperplane directions in this realization, while the anchor only breaks unintended copies. No deep deletion-card hypothesis is being proved at this tiny order. The same guard works for any connected majority-closed cube subset with all coordinates varying. No assertion about p-option palettes whose symbols have no reversal asymmetry is needed.
