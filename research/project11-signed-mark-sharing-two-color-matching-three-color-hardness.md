# Degree-two mark incidence: two retained copies reduce to matching, three can be NP-complete

This sharpens the [coefficient-sharing coloring model](https://github.com/eliottcassidy2000/math/blob/85dfbfb90e54979946224d23822a6fcec43bafa4/research/project11-coefficient-safe-mark-sharing-is-hypergraph-coloring.md) and complements the [tag-core reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/63dfa01b53d9fe9fe5afa708bc532c104c8cc313/sources/project11-signed-unit-coefficient-core-reduction.md). Consider one equal-value mark class, with each original variable having nonzero coefficient in at most two tagged rows. Those coefficients are ±1. Distinct tag variables are not identified. At most two retained classes is polynomial-time decidable for every integer coefficient cap B≥0. At most three retained classes is NP-complete already at cap one with all-positive incidences and exactly two per variable.

## Two classes: signed sums become interval degrees

Let x_j indicate the first retained class. At tag v let T_v be the signed row total and n_v⁻ its number of negative incidences. The two coefficient bounds say the first signed sum lies between max(−B,T_v−B) and min(B,T_v+B). Replace each positive incidence's bit by x_j and each negative incidence's bit by 1−x_j. The new sum is the signed sum plus n_v⁻, so shift both limits by n_v⁻ and clip to [0, number of incidences].

Create one graph vertex per tag. A variable appearing at two tags with equal signs becomes an edge: select it if both incidence bits are one. If the signs differ, create an auxiliary vertex connected to both tags and require degree exactly one there. A variable in just one tag gets an unconstrained degree-zero-or-one leaf. Variables in no tag can be ignored. The shifted tag intervals are exactly degree constraints in this graph. Every choice of a degree-constrained edge set gives a consistent x assignment and conversely. Parallel edges can be kept separately.

For completeness, reduce the interval degree problem to ordinary perfect matching. At a degree-d vertex with interval [l,u], put one node per incident half-edge, d−u mandatory dummy nodes, and u−l optional dummy nodes. Connect each local dummy to all local half-edges, and connect the opposite half-edges of each original edge. Put a clique on all optional dummies. If sum l is odd, add one extra node joined to all optional dummies. An original edge is selected when its half-edges match each other. The d−r unselected half-edges at a vertex must use local dummies, so exactly l≤r≤u is enforced. Conversely, respecting all intervals allows local matches; sum(r−l) optional dummies remain, of the same parity as sum l, so the clique and extra node finish the perfect matching. This also handles signs without assuming the tag graph or its incidence matrix is bipartite.

## Three classes: edge coloring, not vertex coloring

Given a simple cubic graph G, give an equal marked variable X_e of value 2 to each edge e, a separate variable Y of value 6, and each vertex v its own fixed tag Z_v of distinct value greater than 6. Use the vanishing quadratic

    sum_v Z_v (sum_(e incident to v) X_e − Y).

Each shareable variable appears in exactly two rows, both positive. After sharing, the coefficient of Z_v X_C counts edges of color C incident to v. Cap one with three classes is therefore exactly proper three-edge-coloring of a cubic graph. [Holyer's original theorem](https://epubs.siam.org/doi/abs/10.1137/0210055) supplies NP-hardness. A partition remains a polynomial-size certificate.

This is a bounded-incidence test for a tagged coefficient model, not a complexity statement about the entire released Project 11 selector. It suggests a concrete preprocessing step for mixed-depth/common-selector work: count the number of tag rows containing each equal mark before choosing a solver. Two low-incidence classes admit a matching certificate, while the degree-two promise alone does not make a three-class problem easy.
