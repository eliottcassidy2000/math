# Endpoint-only path reports: an exact fixed one-lie budget

The [arbitrary pooled-parity theorem](https://github.com/eliottcassidy2000/math/blob/c59aec7bdcad283133be43d86ff5ab4ce12361ca/research/once-only-pooled-cut-parity-exact-many-band-budget.md) allows any linear functional on a cut. There is an intermediate model between it and a raw-edge bank: a report may be the XOR along **one path** of a connected board, but an endpoint comparison may be used at most once. Different routes with the same endpoints do not give new reports. No raw-edge acquisition cost or internal faults are assumed; each completed path parity is one independently faultable output.

For G disjoint boards of orders n_i, the hidden input is zero or a single nonzero cut on one board. With one adversarial wrong report the exact fixed budget is
```
sum_i ceil(3 n_i/2)       if all n_i≥4;
impossible              otherwise for any board with n_i=2 or 3.
```
An order-one board can simply be omitted. At pentagon, tetrahedron, and Petersen orders, the per-board costs are 8, 6, 15, respectively. The raw physical pentagon is impossible, while the arbitrary-parity pentagon costs 7: this restriction genuinely changes the budget.

## Reduction and construction

A path XOR telescopes to the comparison of its endpoints, so connectivity supplies every edge of the complete comparison graph. Fix a collection of comparisons as a simple graph F on each board. Its noiseless cut word has one 1 for every edge crossing the corresponding vertex partition; the minimum weight is therefore the edge connectivity of F (zero if it is disconnected). The radius-one balls for zero and every possible nonzero cut are disjoint exactly when each F is at least 3-edge-connected. Singleton cuts force minimum degree at least three, giving ceil(3n/2) measurements per board. If n=2 or 3 the complete comparison graph still fails that condition. Even unrestricted adaptive observation cannot fix these small cases: an all-bank ambiguous transcript also defeats any decision tree.

For even n≥4 take a cycle and insert all antipodal matching edges. A cut with fewer than three total crossing edges would have exactly two cycle crossings and no matching crossing. A vertex subset with exactly two cycle crossings is a nonempty proper cyclic interval. It cannot be invariant under the antipodal translation: if the interval is no longer than half a turn it has a matching crossing, and otherwise apply the same argument to its complement. Thus the graph is 3-edge-connected and uses 3n/2 comparisons.

For odd n≥5 start with the even-order construction on n−1 vertices. Replace an edge uv by u–w–v and add w–x to any third old vertex x. For a cut separating any old vertices, the old crossing count is preserved or increased: if uv crossed, one of the two subdivided edges crosses; otherwise either zero or two do. The only remaining nontrivial cut isolates w, of degree three. The resulting graph has ceil(3n/2) comparisons.

The construction treats comparison endpoints as the resource, not the original shape. On a pentagon the odd-order bank really needs path parities that are not raw edges. On Petersen every distinct endpoint pair has a path of length at most two, so the optimum can be achieved using only raw or two-edge parities (though raw edges already suffice there). No Collatz table is claimed to supply such parity outputs. This is a fixed-bank theorem; the feedback optimum of this intermediate model is a separate question.
