# Exact lift score is fixed-parameter tractable in repeated forest types

The [fiber-alphabet hardness](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) survives on star forests, and its [color-packed refinement](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) makes the alphabet smaller still. There is a different parameter under which the exact decision problem **is** fixed-parameter tractable: the number of repeated rooted types, including their actual child multiplicity profiles. Neither bounded branching nor small physical weights are required. The forest can itself be represented by an acyclic grammar with binary multiplicities, even when it unfolds to exponentially many eligible vertices.

## Record transition counts, not individual roots

A rooted type i has physical size s_i, frozen-neighbor weight f_i, and exactly m_ij children of type j at every occurrence. Order the types with all children later. There are R_i roots of type i. The unit signs are a,b∈{−1,0,1}; type-dependent sign lists may also be imposed. For the usual promised legal unit-resize model, a vertex contributes f_i a from its frozen edges, and a parent–child edge contributes s_j a+s_i b+ab. Hence a balance and exact score are linear in vertex-state and edge-state counts, even though the original expression is quadratic per edge.

Use three arrays of nonnegative integer counts:
- r_i(a): roots of type i in state a;
- x_i(a): all occurrences of type i in state a;
- y_ij(a,b): child slots of type j, at type-i parents in state a, assigned child state b.

The exact constraints are
```
sum_a r_i(a) = R_i
sum_b y_ij(a,b) = m_ij x_i(a)
x_j(b) = r_j(b) + sum_(i,a) y_ij(a,b)
sum_(i,a) a x_i(a) = required balance
sum_(i,a) f_i a x_i(a) + sum_(ij,a,b) (s_j a+s_i b+ab)y_ij(a,b)
    = required score .
```
Setting disallowed counts to zero handles state-list restrictions. Any actual forest labeling supplies such counts. Conversely, assign the root states according to r. Process parent types in order. For each (i,a,j) the aggregate number of available j-child slots is exactly m_ij x_i(a); distribute the demanded child states arbitrarily over those distinct slots. The incoming equalities guarantee that all occurrences of every child type have exactly the prescribed state counts when reached. There are no further couplings, because the children are separate occurrences, not shared vertices. This recovers a real move with the same ledgers. It is important that the grammar is unfolded, not a DAG whose child is a shared object.

There are at most 6d+9d² variables for d rooted types. All coefficients and specified targets remain in binary; no physical lift or forest expansion is needed. [Fixed-dimensional integer programming](https://pubsonline.informs.org/doi/abs/10.1287/moor.12.3.415) gives decision and a compressed witness in f(d) times a fixed polynomial in the input bit length. The natural witness is the ledger with the top-down rule, not a list of exponentially many resized vertices. This is a decision result, not a claim that counting feasible ledgers counts moves: one ledger can represent many assignments.

For a concrete separating corollary, disjoint stars with t fiber sizes, maximum degree Δ, and f_i determined by the local size list admit just a function of t and Δ many rooted types. More generally high degree is fine if each star center draws from a bounded repertoire of leaf profiles. The hardness stars encode many different profiles via repeated leaves of the same size, so this does not contradict alphabet-only hardness. If frozen weights vary independently, their distinct values must also be included in the type label. A promised actual cap-one base with one fixed private completion per eligible edge is compatible with the model; the calculation does not extend legal resize guarantees to arbitrary physical lifts.

## Lift from single vertices to repeated separator bags

The same argument works for a tree decomposition whose rooted production grammar has a bounded number of bag types and bounded bag width. A state is a sign vector on a bag. A transition specifies the positions identified in the child separator, and only consistent state pairs are allowed. Each production has fixed multiplicities of its transition types. Charge every physical vertex or edge exactly once, at its assigned bag; the type includes this local charging table (or can be refined by its incoming separator if necessary). Replace the vertex-state margins by bag-state margins in the displayed system. Each child slot receives a compatible state vector, and the connected-bag condition ensures consistency across all occurrences of each physical vertex. Thus the number of ILP variables depends only on bag width and the number of template and separator types, not on the unfolded tree size or score range. This is a different tradeoff from [the width/alphabet register decoder](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md), which does not require repetitive profiles and can also count and sample.

[Replay](./erdos600_exact_score_repeated_forest_grammar_replay_20261214.js): transition-count allocations and literal brute-force signs gave identical joint balance/score sets in 120 small grammar fixtures, using physical coefficients above 2^40. The mathematical top-down argument is independent of this finite check.
