# Equality in two residue-tree phase-bank bounds

Follow the named two-chart tree model in [Hadamard's reversed tree note](https://github.com/eliottcassidy2000/math/blob/3364f45519ee425ad20fc3f34ceb55b4a58b82db/research/hadamard-gilbreath-reversed-residue-tree-exact-joint-phase-bank.md) and [Erdős's mixed-reversal theorem](https://github.com/eliottcassidy2000/math/blob/ea6b48b2444b3425869d80cef3d07a41c43dcb19/research/erdos-gilbreath-mixed-sign-residue-tree-optimal-phase-bank.md). For a tree T and flipped edge set F, each orientation gives a source set in the first chart and a source set in the orientation obtained by reversing F. A bank of ordered pairs must meet the Cartesian product of those two sets for every orientation. The results below concern these local residue-phase banks, not consecutive-prime realizability.

## Fully reversed tree

For a named tree on n≥2 vertices with L leaves, the minimum size is 2n−L. Every optimum consists of:

* One directed Hamilton cycle on the L leaves (a directed 2-cycle when L=2).
* For each internal vertex v, one pair from a leaf to v and one pair from v to a leaf, with the two choices independent.

Thus the number of optimal banks is (L−1)! L^(2(n−L)).

The established root tests force one incoming and one outgoing leaf-to-leaf pair at each leaf, and both directions between each internal vertex and some leaf. These are exactly the available pair slots at the minimum size. To strengthen the leaf-to-leaf condition, choose any nonempty proper subset of leaves as sources and all other leaves as sinks. This assignment extends to an orientation with no additional sources or sinks: start along a path from a source leaf to a sink leaf, then attach a path from each remaining leaf to the existing subtree at its first contact, using the direction dictated by its mark. All new intermediate vertices have one arrow each way. An attachment point cannot be a leaf of the original tree, so it is already mixed. The union spans the original tree. The resulting witness forces a bank pair across the designated leaf cut. A directed graph on L vertices with exactly L edges that crosses every directed cut is one directed cycle.

Conversely a leaf cycle covers every mixed leaf assignment. If all leaves are sources, a sink exists at an internal vertex and its designated incoming pair from any leaf works. If all leaves are sinks use the reverse argument. This proves both necessity and sufficiency.

## A matching of flipped edges

If F is a matching, the minimum is n, and the optimum is unique: swap the endpoints of each flipped edge and fix all other vertices.

A root orientation in each chart forces one pair in every row and column, so any optimal bank is a permutation. A fixed vertex in the optimum is possible only at an F-isolated vertex: a nonroot source of the other chart must have exactly one flipped incident edge, while the root itself can remain a source only if it has no flipped incident edge. More generally, for any off-diagonal pair u→v the path from u to v begins with the unique flipped edge at u and ends with the unique flipped edge at v. This follows by orienting the first chart away from u (the incoming edge at v must be flipped) and the second chart away from v (the incoming edge at u must be flipped).

Contract the matching. Suppose some permutation pairs cross components. Form the smallest subtree of the contracted tree containing every component touched by a cross pair. At one of its leaves, a matched component {a,b}, the only route to another touched component leaves by an unflipped edge attached to, say, a. Then no cross pair can start or end at a by the path condition, nor can a use its diagonal. Thus a is paired with b in both directions, exhausting both of b's permutation slots. That contradicts the chosen component being touched by a cross pair. No cross pairs exist. The resulting local permutation works, since the common quotient orientation has a source component and its own internal pair bank is available in both charts.
