# Two periods behind the area-840 contact graph

**Proved and replayed.** The area-840 contacts have crossing numbers 1 before, and 2 after, the fourth leaf. On a torus, both have precisely two independent cycle constraints beyond the face tests. This produces a concrete place to store two simultaneous carries. The order geometry has a separate and much larger nonplanarity cost: the graphical permutohedra have chamber-graph genus at least 62 and 458 respectively.

This builds on the [arithmetic bicliques](../triple_15_112_113_20261201/ARITHMETIC.md), [Zeckendorf rank-drop example](../area840_zeckendorf_operation_strands_20261201/README.md), and earlier [transitive flip graph](../../../01-canon/theorems/THM-207-permutohedron-transitive.md), [signed flags](../session59_f1_geometry_and_information_20261025/signed-flags/THEOREM.md), and [pointed-monoid slot phases](../session320_second_moments_and_native_contexts_20261113/F1_SLOT_GEOMETRY.md). The contact graph, the graph of perfect matchings, and the order-chamber graph are three different objects.

## 1. Planar crossing cost and a small Coxeter chart

The old 3 anchors and 3 leaves induce K₃,₃. Dilate by 132² and the additional leaf 211446577 gives K₃,₄ on the same marked roles. The verifier uses these integer drawing coordinates in vertex order: anchors 0,1,2 followed by leaves 3,4,5,6.

```text
(2,3), (-4,-3), (1,-1), (1,4), (2,1), (4,-2), (3,-1).
```

The first six sites have exactly one crossing, between (1,4) and (2,3). The fourth leaf adds exactly one, between (1,6) and (2,5). These are optimal even for curved drawing edges. K₃,₃ is nonplanar by the bipartite Euler bound. In a good drawing of K₃,₄, restrict to each of its four copies of K₃,₃ on three leaves. Each needs a crossing and each crossing uses two different leaves, contributing to exactly two of the four restrictions. Thus at least two crossings are needed. The minimum edge deletions for planarity are likewise one and two: the drawing proves the upper bounds, and deleting one edge of K₃,₄ leaves a K₃,₃ omitting the incident leaf.

There is a different six-node graph: represent a perfect matching on the original board by a permutation of its three leaves. Exchange two anchors' assigned leaves for a move. All transpositions are allowed, so each even permutation meets each odd one, giving another K₃,₃. Requiring exchanges of adjacent anchor positions instead gives the planar six-cycle, the order-three Coxeter permutohedron. It still reaches all six matchings. An omitted exchange of positions 1 and 3 takes three adjacent exchanges, either s₁s₂s₁ or s₂s₁s₂. The resulting matching agrees but the intermediate contacts need not agree. This is a planar **navigation chart**, not a planar embedding of all one-step exchanges, and the two different K₃,₃ graphs are not canonically the same.

## 2. The torus retains exactly two carry equations

Cyclic neighbor orders give cellular embeddings on the oriented torus. For K₃,₃ use (3,4,5) at each anchor and (0,1,2) at each leaf; the three faces are hexagons. For K₃,₄ the orders are

```text
0: 3 4 5 6    1: 3 4 6 5    2: 3 5 4 6
3: 0 1 2      4: 0 1 2      5: 0 2 1      6: 0 1 2
```

The faces are three squares and two hexagons, giving Euler characteristic zero. Orient each contact from anchor to leaf and put an additive label w on it. The arithmetic condition is w(a,l)=A(a)+L(l); equivalently w is an ordinary oriented potential difference with potential −A on anchors and L on leaves. The condition holds precisely if the signed sum on every closed walk vanishes, and, if it holds, one pinned label suffices to reconstruct all others. Without the pin the additive gauge is A→A+t, L→L−t. No lattice inversion or division is required: integrate along any spanning tree.

There is a common concrete choice of the two period checks for both boards. Use the tree of all contacts incident to 0 plus edges (1,3),(2,3), and take two fundamental cycles (0,3,1,4,0) and (0,3,1,5,0). The verifier projects cycles to their chord coefficients and finds that these two rows together with all but one face row have determinant ±1. Thus their signed sums give a complete test over **any** abelian coefficient group, rather than merely over a field with hidden torsion. Face checks alone leave two freely specifiable periods. The fourth leaf adds two face constraints but does not change the number of global periods.

The same proof gives a concrete pointed-monoid count. With unit group C_m and no additive field operation, a unit edge labeling modulo vertex rescaling has m⁴ choices for K₃,₃ or m⁶ for K₃,₄: normalize the tree and read each chord. Requiring each oriented face product to equal 1 leaves exactly m² choices in both cases. Requiring both periods to be trivial then leaves one class. This is the contact-cycle analogue of the [older missing clutching phase](../session320_second_moments_and_native_contexts_20261113/F1_SLOT_GEOMETRY.md). Over a finite field the unit comparison uses m=q−1. At the single-unit monoid there is one phase, not a field with an addition operation.

On the K₃,₃ torus, the actual embedded-graph rotation a→a+1 mod 3 of the anchors preserves the cyclic orders. On integral homology it takes the two period cycles to rows (−1,1), (−1,0) modulo faces. This matrix has order three, not one. At m=2 its action (or the dual on period readings) cycles the three nontrivial sign classes. This is a genuine geometric counterpart of the old three nonzero Zeckendorf charges by the order-three F₂ action. It does not identify a Zeckendorf number carry with a topological period. In particular the [two-coordinate fourth-star obstruction](../moore57_area840_coupled_carries_20261201/README.md) concerns contact permutations and integer budgets, not this torus. The transferable lesson is to test both periods on the same chosen labels, not separately.

The old rank-drop witness is still indistinguishable by all these tests using normalized cross-sums: their values agree contact by contact, so any cycle-derived statistic agrees, not just their zeros. A pin on an actual normalized vertex potential (and the scale convention) restores information that the edges cannot see. Adding a planar embedding or combining two edge periods does not itself supply that pin.

## 3. Planarity of the graphical permutohedron is much stricter

Let Z_G be the Minkowski sum of segments [e_u,e_v] over edges uv of G; see [Postnikov's graphical zonotope construction](https://math.mit.edu/~apost/papers/permutohedron_full.pdf). It is the full permutohedron for G complete. Its vertices are chambers of the graphic arrangement, equivalently acyclic orientations, and edges flip a single crossing sign. One can get the same chamber graph from the full permutohedron by identifying orders that induce the same orientation on contacts: the orders in one class are linear extensions of one poset. They are connected by adjacent incomparable swaps (move the desired first item to the front across items incomparable to it, and induct), and none of those swaps changes a contact.

**Criterion.** The chamber graph is planar if and only if |V(G)|−c(G)≤3. Indeed this number is the zonotope dimension d, since the spanning forest gives a basis of contact differences. In dimension at most 3 the boundary of the polytope provides the planar drawing (the point, segment, and polygon cases are immediate). In dimension d≥4 each polytope vertex has degree at least d by its full-dimensional tangent cone. The chamber graph is simple and bipartite, since a sign flip changes parity, so planarity would give 4V≤2E≤4V−8, impossible.

For either contact board, keeping a planar **subarrangement** can retain at most four of its contacts. Indeed rank at most 3 on a bipartite graph gives at most three edges in a forest; a cycle must be a 4-cycle using all the rank, with no room for any other edge. A 4-cycle attains four. Thus making the chamber graph planar by removing contact generators needs exactly 5 or 8 removals, instead of 1 or 2 for the contact drawing itself.

The verified f-vectors from vertices through whole polytope are (230,702,756,330,48,1) and (1066,3960,5508,3524,1008,98,1). To reproduce them, sweep over all weak vertex orders, recording each contact's sign. A face is determined by the sign vector; its dimension is the rank of its zero contacts. The bipartite Euler inequality E≤2V−4+4g now gives the bounds 62 and 458 for the orientable genera of the chamber graphs. The exact genera are not claimed.

## 4. Two q→1 specializations on the same graph disagree

For the split toric scheme of the normal fan of Z_G, the orbit decomposition gives one copy of G_m^k per k-dimensional face; hence its finite-field count is Σ_k f_k(q−1)^k. The constant term at q=1 reads exactly the 230 or 1066 order chambers. This is a literal split orbit count, different from the projective slot-phase count and from the signed flag polynomials of the full order space.

The open complement of the graphic arrangement has point count χ_G(q), the number of distinct contact-endpoint colorings. For K₃,ₙ, first assign the three anchors exactly j colors and then use any of the q−j other colors at each leaf:
```text
χ(q) = Σ_{j=1}^3 S(3,j)(q)_j(q−j)^n.
```
Its q−1 polynomials have negative coefficients: at n=3 the coefficient of (q−1)^2 is −6; at n=4 the coefficient of (q−1) is −13. Consequently this complement cannot have a split torus decomposition giving a uniform point count over finite fields, just as in the repo's [earlier torification test](../session59_f1_geometry_and_information_20261025/toric-shared-roots/TORIFICATION_OBSTRUCTION.md). This does not rule out every model called F₁. The associated toric scheme and the open hyperplane complement are different geometric constructions; their q→1 readings must not be exchanged even for the same contact graph.

Run `python3 verify.py` for integer drawing checks, the two torus rotation systems and integral periods, the order-three action, the face counts, and the coefficient tests.
