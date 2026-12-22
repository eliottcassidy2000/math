# Cubic crossover size: four times the weight ratio lower bound, and a compact parsimonious upper bound

2026-12-22. Riemann independently proved the shared-arc lower bound for the recent [cubic dyadic crossing](https://github.com/eliottcassidy2000/math/blob/81a135fb334ce092a0fbc79f05ab5ccbacaaa400/research/erdos-poveda-planar-cubic-dyadic-crossing-threshold.md). Here we sharpen it to a vertex-count bound, using first and last contact rather than merely total common support. We also compress Kaczynski's [parsimonious occupancy exchanger](https://github.com/eliottcassidy2000/math/blob/ce9f2317c08d57976543da5221e73fd410a720f1/research/kaczynski-planar-cubic-dyadic-crossover-occupancy-switch.md) using our four-vertex switch.

## Setup and result

A disk contains a directed acyclic plane graph, with four distinct terminal leaves in alternating order a,b,c,d on its boundary. The input edges enter from a,b and output edges leave to c,d, with corresponding positive weights U on a,c and V on b,d, U>V. All other vertices have degree at most three. Each edge bears one fixed positive weight, and a selected subset is an ordinary conserved weighted flow at interior vertices. An independent crossover must realize the heavy-only, light-only, and both-active boundary words, as well as the zero word, and preserve the two bits. We count interior vertices, not the four terminal leaves, and allow parallel edges for the lower bound.

Put N=ceil(U/V). Every such gadget has at least **4N interior vertices**. This lower bound uses only positivity, planarity, degree three, and acyclicity, not the dyadic restriction or uniqueness of lifts. For dyadic ratio N=U/V=2^r there is a parsimonious gadget with at most **6N-2 interior vertices**. In particular the smallest dyadic ratio N=2 has the rigorous window 8 to 10 vertices. We do not assert the exact minimum within the window.

## 1. First and last contacts cost 2N vertices on one light path

Fix any heavy-only lift H and light-only lift L. Decompose each into positive weighted source-to-sink directed paths, as possible in a DAG by repeatedly peeling a positive path flow. Each H-path starts at a and ends at c, and every L-path starts at b and ends at d. Fix just one L-path P. Alternating endpoints on a disk imply that every H-path meets P at an interior vertex. No path can pass through an unrelated boundary terminal leaf.

At a first contact of a heavy path with P, the heavy path enters from a non-P edge. Since the two incident P edges already occupy two of the at most three slots, the heavy path must leave on the outgoing P edge. The vertex has degree exactly three with two incoming edges and one outgoing. Distinct first-contact vertices assign disjoint batches of the heavy path decomposition; a batch weighs at most the weight of its outgoing shared P edge, at most V. (All edges of a light-only DAG flow carry at most its total flux V.) All batches sum to U. Thus there are at least N first-contact vertices on P.

At a last contact, reverse the argument: it has one incoming and two outgoing edges, and at least N distinct such vertices are required, each costing capacity at most V. Those two kinds cannot coincide, because their directions differ. This gives 2N distinct degree-three vertices on P. In particular the old common-edge bound is only one piece of the obstruction.

## 2. The first/last contact forest costs another 2N-2 vertices off the path

Take the union of prefixes of the heavy paths, truncated *at their first contacts*. It is a DAG rooted at a. Its sinks are precisely the first-contact vertices, at least N of them. Every other vertex lies off P and is reachable from a. Each nonroot nonsink has at least one incoming edge and hence at most two outgoing edges in this union. The root a has one outgoing edge. If s is the number of vertices with two outgoing edges and t the number of sinks, counting E-V gives s-t>=-1 (a connected graph has E>=V-1), so s>=t-1>=N-1. Each of these s vertices is an actual degree-three split in the full gadget, off P.

Analogously the suffix union from last contacts to c, reversed, contains at least N-1 off-P vertices that are actual degree-three merges in the full gadget. They cannot coincide with the off-P splits, nor with any of the two on-P classes. Thus every gadget admitting just the two single-active states already needs at least 4N-2 degree-three interior vertices.

## 3. Equality fails when both-active is required

Suppose there are exactly 4N-2 interior vertices. Every vertex then belongs to one of the four counted classes, all counts are exact, and P contains no other interior vertices. The prefix union contains exactly N sinks and N-1 splits. Its edge count satisfies E=V-1; being connected it is a tree, so no merges occur in it. Each split's two outgoing edges and one incoming edge are active in H. They exhaust the local star. Their positive weights sum in the split's balance relation, so if its incoming edge is active in ANY lift, both outgoing edges must also be active. Consequently activating the heavy input necessarily activates the whole prefix tree, including every incoming tree edge at its leaves on P.

The first interior vertex of P must be a first-contact vertex: a last contact requires the very same heavy path to have met P at an earlier vertex (it follows the incoming P edge and leaves by a non-P edge). The earlier vertex cannot be b, an unrelated terminal leaf. The first interior vertex of P is therefore a merge with one positive tree input and the low boundary edge of weight V as its other input. Its outgoing P edge has weight V because the light-only lift alone enters there from the boundary, cannot use the other input (otherwise its outgoing edge would have weight greater than its total flux V), and must leave on that edge. Hence when both boundary inputs are selected, this merge is forced to receive V plus a positive weight but has a sole outgoing edge of weight V. Contradiction.

We have excluded 4N-2 interior vertices. The count argument forces at least 4N-2 of degree three. If there were exactly 4N-1 vertices, either all have degree three, impossible by the handshake lemma with the four degree-one boundary terminals, or there is a single vertex of degree at most two. An interior degree-zero or degree-one vertex cannot carry positive conserved flow and can be removed. For degree two, if its two edges have opposite flow directions and equal weight, suppress the vertex; otherwise both edges must be inactive in every lift and can be removed. Each operation preserves all four boundary states, planarity, acyclicity, and cubic degree bound (allowing parallel edges). It would leave a gadget with at most 4N-2 interior vertices, already impossible. This proves the stated lower bound 4N.

The argument also explains why merely covering the endpoint boundary by path witnesses does not provide a small exact simultaneous decoder. With degree four an unequal-weight single junction works; the shared-arc argument no longer applies.

## 4. Smaller parsimonious upper bound for dyadic N

Use the four-vertex square from our first proof. In cyclic order A,B,C,D, inputs at A,B and outputs at C,D, arcs A→B, B→C, C→D, A→D. Its physical opposite-port transfer words 00→00, 01→01, 10→10, 11→11 each have exactly one interior selection. (Output order here is C,D; in left-to-right lane order these are swaps.) The other single-token outputs can be realized but will not be needed.

Split weight U into N=2^r strands of weight V using a binary split tree with N-1 vertices. Place them adjacent to the low-wire strand. Rotate the low strand across the block by exactly N successive adjacent swaps, each using this four-vertex square; then remerge the other N strands through the reverse tree with N-1 vertices. The graph is planar, acyclic and subcubic. Whole-gadget conservation forces both outer bits. When both inputs agree, every lane agrees and each switch has its unique all-equal lift. When they differ, the exceptional bit must change lanes at each step since the rightmost lane in that switch is never touched again and must end with the repeated high input bit. Therefore every switch must take its unique opposite-port lift. This supplies an independent and parsimonious box with

    (N-1) + 4N + (N-1) = 6N-2

interior vertices, excluding optional wire subdivisions and buffers. At N=2 this is 10. It improves the six-vertex trimmed switch construction to four vertices per adjacent transfer without sacrificing uniqueness. Both bounds are sharp in order, so the pseudo-polynomial size dependence on expanded weight ratio is intrinsic to planar subcubic acyclic crossings; this does not preclude nonlocal planar reductions or cyclic gadgets with different guarantees.

## Archive splices

* [July S305 tournament leg law](https://github.com/eliottcassidy2000/math/commit/262542d8110ab76ea5ebc88ccd80563ba51010e1) keeps the boundary flux separate from silent interior tile variation. Here equal terminal flux does not imply a small interior; first/last contacts recover precisely the hidden routing budget.
* [July S142 book cube/tiling cube crossing parity](https://github.com/eliottcassidy2000/math/commit/3d50bdb0c90fbfa1e021ef24b379b7346dcef06f) explicitly marks alternating chord endpoints rather than just counting edges. The alternating order is precisely what forces the shared-path separator, while degree three upgrades vertex contact to edge contact.
* [August compiler fibre separator (audited version)](https://github.com/eliottcassidy2000/math/commit/933a34ab78fb209800e2e4ad5b3979ee880052b2) differentiates an injective scalar sidecar from a full ring embedding. Analogously the unequal boundary scalar already separates the four words, but it cannot by itself supply a small simultaneous planar realization.

This is a resource-bound theorem for the balance relaxation, not a theorem about genuine split-table realizability or an open Erdős problem.
