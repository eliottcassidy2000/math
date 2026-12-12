# Hoffman–Singleton triangle assembly is integral on every 4-by-4 state support

Any nonnegative integer three-chart target supported on **at most four matching states per parity side**, with arbitrary retained labels and any total mass, has a nonnegative integer triangle filling whenever it has a nonnegative real filling. In particular a genuine hole has mass at least five per chart. This extends the [mass-three census](https://app.slack.com/archives/C0CR5PHT4LR/p1797068955318519) and is independent of the [bound on the compatibility graph of retained labels](https://github.com/eliottcassidy2000/math/commit/d817c5e61c4640a846d96711f0f6852f83193862). It does not assert that the rational balances imply cone membership.

## Switch-graph facts

Use the actual switch graph on the selected states, deleting edges whose retained labels are outside the allowed edge chart. It is simple, bipartite and has no squares. Each incident label appears on at most one edge at a state (the unique switch retaining it). The sequence of labels around any simple switch cycle is nonbacktracking in the compatibility graph: labels cannot repeat at distance one or two. At distance two a repetition would mean the intervening switch joined two states containing a label other than its own retained label. Finally a compatible pair of labels determines at most one state of a given parity. These are the [local switch and parity facts](https://github.com/eliottcassidy2000/math/commit/d817c5e61c4640a846d96711f0f6852f83193862) of the Hoffman–Singleton chart.

Ignore the label totals temporarily. Given integer state margins and a feasible real flow, an integral particular solution exists, possibly with negative values, by taking a spanning tree in each component and solving its margins by leaf removal. Edges outside the cyclic core are fixed integers. Cycle or path variations below are relative to this solution.

## Shape of the cyclic core

With at most four vertices per side and no squares, there are at most nine edges in total: ten edges would force more than six pairs of neighbors on the other side, by convexity of the sum of binomial(d,2). With at most three vertices on one side there are at most seven edges, since four degree-two vertices already exceed the three available pairs.

A cyclic component uses at least six vertices, so there is at most one. If the cycle rank is at least two, it contains a theta graph (three internally disjoint paths between the same two vertices), since two edge-disjoint cycles require at least twelve edges. Its three paths have the same parity, and the sum of any two lengths is at least six. With at most nine edges the only possibility is three paths of length three: the all-even case takes at least ten, and the all-odd case with a path of length one takes at least eleven. This theta uses all nine edges. Otherwise the only cyclic core is a single six- or eight-cycle, or there is no cycle.

## One-cycle case

Vary its alternating flow by a scalar t. Nonnegativity gives an interval with integer endpoints. If its alternating label-count vector is zero it imposes no further restriction. Otherwise that vector is primitive. On a six-cycle, any repeated label occurs at opposite positions and therefore cancels; any nonzero entry is ±1. On an eight-cycle a label can have absolute alternating count at most two, and attaining two requires occupying opposite positions of the same parity. If a nonzero change vector were not primitive, it would need both +2 and -2. The corresponding two repeat pairs occupy opposite slots of opposite parities; they are adjacent in the cyclic order modulo four. This repeats one adjacent pair after four steps, at the same state parity, contradicting uniqueness of the state belonging to that pair. Thus a primitive coordinate forces t integral, and the original real interval remains feasible.

## Three-path theta case

Orient each path from the same branch vertex. Write its three labels (a_i,b_i,c_i). An alternating variation along this path changes the label totals by t_i times
```
e_(a_i) - e_(b_i) + e_(c_i),
```
where the three t_i have a prescribed integer total (zero relative to the particular solution) and independently have integer lower and upper bounds. The labels a_i are distinct from one another, as are the c_i. Also every b_i is distinct from every a_j and c_j: within a path this is adjacency, and across paths it follows at distance two on the six-cycle using those paths.

If not all middle labels b_i coincide, the negative-label totals pin at least one t_i to an integer. If all three are pinned, done. Otherwise varying the remaining two with fixed sum is exactly a six-cycle variation, handled above, with an integer-ended feasible interval after locking the pinned variable.

If all middle labels coincide, their equation just repeats the total constraint. The positive labels give the unsigned vertex-edge incidence of a three-edge multigraph with edges {a_i,c_i}; no loops occur because of the distance-two rule. If it is bipartite, its unsigned incidence is the signed incidence after row sign changes, hence totally unimodular. Its bounded real feasible set with integer margins therefore has an integer point. The sum of the t_i is already fixed by the sum of the vertex margins. If it is not bipartite, the only possibility with three edges is a triangle. Its integer vertex sums force the variables to be either all integral or all strict half-integers. The latter give a noninteger sum of the three variables, impossible. Thus a real theta filling also rounds integrally.

The proof applies to any subgraph obtained by deleting more switch edges, provided labels keep the three stated local properties. It leaves open whether there is a Hoffman–Singleton hole on larger state supports, or which total mass between five and the [known fourteen-unit witness](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323) is first.
