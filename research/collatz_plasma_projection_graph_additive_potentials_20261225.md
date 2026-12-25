# The Plasma projection graph has additive integer potentials on almost all edges

Higher signed separation in the [actual retained Plasma family](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L1250-L1570) was extended to subexponential coefficient budgets in [this proof](https://github.com/eliottcassidy2000/each-problem/commit/161fd9c37f7a8389adfa54fa919d4bd5b85c9f6e). It gives more than common-neighbor pair separation: on a low-diameter decomposition of the projection graph, the actual starting integer is an additive potential of the two side vertices. In each component every short relation of one side also lifts into a full observation relation along named paths. This is not an assumption of a rectangular completion of the graph.

## Theorem

Let G_m be the finite simple bipartite graph of the retained full records, split into source left/right sides. Each edge (u,v) has its distinct actual starting integer x_(u,v)∈[1,2^m]. The edges are uniquely determined by the combined symbol vector, by separation. For all sufficiently large m there is a subgraph G'_m retaining (1−o(1)) of the edges such that:

1. Each nonisolated component has diameter O(m²).
2. In each component there are integer potentials A(u),D(v), with absolute values O(m² 2^m) after a choice of gauge, such that on every retained edge
       x_(u,v)=A(u)+D(v).
   In particular distinct edges have distinct numerical sums, including among different components in their respective gauges.
3. Any side difference between two vertices in the same component is the restriction of a signed sum of O(m²) full symbol records, vanishing on the other side. Its actual signed starting-integer sum is exactly the potential difference. This applies even when the two vertices have no common neighbor.
4. More generally every integer relation among same-side differences, inside or across these components, with subexponential l1 budget (after accounting for the path length) forces the corresponding relation among the integer potential differences. The original small completion bound applies to these path-induced differences.

## Proof

A low-diameter partition can be built by growing BFS balls in the current remaining graph using degree volume. Take ε=1/max(2,m). Starting from any nonisolated center, some radius r=O(log(2E)/ε)=O(m²) has next-layer volume at most ε times current ball volume: otherwise volume grows by factor >1+ε at each step, soon exceeding 2E. Remove the ball as one part, deleting its boundary edges. The number of deleted edges is at most the next-layer volume, hence at most ε times removed volume. Summing over all removal steps gives at most 2ε E boundary deletions. Paths from the center to its ball vertices remain inside the induced part, giving diameter at most 2r. Isolated vertices can be discarded.

In a part, take a BFS spanning tree. Every non-tree edge together with its tree path creates an even fundamental cycle of length O(m²). The alternating sum of full symbol vectors around such a cycle is identically zero, since each side vertex occurs once with each sign. By the subexponential signed separation theorem, the same alternating sum of actual starts is zero, uniformly. Assign a potential zero at one root and extend potentials along the tree by the edge equations. The cycle identities force every non-tree edge equation as well. Each assigned value is an alternating signed sum along a tree path of length O(m²), proving the magnitude bound.

For two left vertices u_0,u_1, take a tree path of even length between them. Alternate the signs of the edge records, first negative and last positive. The left projection telescopes to u_1−u_0, while every right vertex cancels. The same alternating sum of start labels telescopes to A(u_1)−A(u_0). The symmetric statement holds on the right. Combining finitely or subexponentially many such path differences and applying signed separation proves the relation statement. To count completions, use the source argument on these combinations of records: two path-induced differences agreeing on one opposite list and the entire common zero side force exact zero observed site sums for their difference. Each omitted site integer and increment admits the original subexponential-in-reserve-scale number of choices. The extra polynomial factor O(m²) in coefficient norm does not change the exponents.

## Component-sensitive higher projection inequality

Use j0 lists per side in the source construction and let M0=2^((3nε+o(1))m) be the original completion allowance (the improved two-ε version can also be substituted). For component C let a_C,b_C be its nonisolated left/right sizes. Set
    L_k=sum_C a_C^k,   R_k=sum_C b_C^k.
These count *all* ordered k-tuples from a single side of a single component, not just those with a common neighbor.

At a local coordinate i write N_(i,k)(h_2,...,h_k) for the number of ordered k-tuples of allowed symbols whose differences from their first symbol are the indicated tuple. The path argument above proves that the full (k−1)-tuple of side differences has at most M0^(k−1) possibilities over its restriction to any list, since this holds for each individual difference. It follows by applying the source Holder argument across its j0 lists that, for each fixed k≥2,
    L_k ≤ M0^(k−1) ∏_(i∈L)(sum_h N_(i,k)(h)^j0)^(1/j0),
and analogously for R_k. This uses the original symbol alphabet, or an injectively replaced compressed one if its signed separation is independently proved. Higher coefficient budgets allow k to grow in the path identities, but an asymptotic bound on the product and M0^(k−1) is a separate question.

If c is the number of parts with edges, arbitrary edge support satisfies
    E'≤sum_C a_C b_C≤ c^(1−2/k) (L_k R_k)^(1/k).
This is the component-sensitive replacement for the higher common-neighbor inequality. In particular if a high-cardinality family has a subexponential number of low-diameter components, it has no side-entropy penalty c^(1−2/k) at the leading exponential scale. If components are numerous, the penalty is real.

For example on a flat profile each coordinate has at most 2^((H_2(1/θ)+o(1))B) allowed symbols, call this A_i. Trivially N_(i,k)(h)≤A_i and sum_h N_(i,k)(h)=A_i^k, so sum_h N_(i,k)(h)^j0≤A_i^(j0+k−1). This yields the explicit component-count constraint
    log_2 E'/m ≤ (1−2/k) log_2 c/m
      + [n B/m · H_2(1/θ) · (j0+k−1)/(j0 k)]
      + [2(k−1)/k] log_2 M0/m + o(1).
At the source's j0=12 near-critical flat limit nB/m=24/13 and log M0/m→0, a family with exponent α must have component-count exponent at least (α−2H_2(1/θ)/13) in the limit k→∞. For α≈0.9083 this is about 0.762. The inequality is only informative about any such small-diameter decomposition; it does not prove that the actual graph has fewer components. It explains why a single giant shallow component cannot realize the worst remaining entropy. In particular a proof cannot simply assume the projection graph is a well-mixed dense bipartite graph.

## Crosswalk

- [Near-flat additive energy transfer](https://github.com/eliottcassidy2000/math/commit/50d80454cb2d7c76a74b7704d7f637ad17942af2): the same path-induced differences admit small actual-sum fibers when the common future-minimum drift vanishes. Signed sums satisfy the same counting argument with the total absolute coefficients, rather than the number of summands, as budget.
- [Coincident-channel linear certificate](https://github.com/eliottcassidy2000/math/commit/5c4217b4af23dcc5e425eda57cc4929e769d8488) retains actual compatible linear relations.
- [Flat concatenation barrier](https://github.com/eliottcassidy2000/math/commit/534ac7355732b0c55ed2ffd3dac356ca5d2c6a73): local alphabet moment estimates alone can ignore a global graph relation.
- [Bridge-graph ledger](https://github.com/eliottcassidy2000/math/commit/6d6bb10a1e00b1a7108680ab241aae4ad9a2027a) distinguishes physical endpoints from an aggregate network count.

The unproved step toward a smaller global exponent is controlling the number and relative translations of those numerous components, or extracting their actual sumset restrictions. No improved distinct-image exponent or Collatz proof follows here.
