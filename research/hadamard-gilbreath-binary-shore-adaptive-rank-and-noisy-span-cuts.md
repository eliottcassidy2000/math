# Binary shores: an exact adaptive lower bound and fault-tolerant span banks

This extends the [paired ternary adaptive bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797904091152629) and the [many-unit separated-block model](https://github.com/eliottcassidy2000/math/blob/c26eaff80ffbbbaf3823064e1249d32c302ad421/research/hardy-gilbreath-multiunit-adaptive-paired-ternary-bound.md). It concerns whole formal-tape recovery, not prime adjacency or the leading wall.

## Model and exact reduction

Put one unit on each of n disjoint, clockwise-ordered live arcs. Each arc has two possible slots, with unknown bit b_i indicating which slot is occupied. Use a cut between the two slots as the named boundary for that arc. Contributions from fully included arcs are constants. A cyclic span cutting exactly one live pair reports ±b_i up to a constant; a span cutting two reports ±(b_i−b_j) up to a constant. In clockwise coordinates the two cuts have opposite senses. Both kinds of probe are available: for an anchor use a boundary between live arcs (or the singleton of one candidate slot), and for a pair use the two named boundaries. A span cutting neither is constant. Write b_0=0 for the common anchor. Every probe is an edge of the graph on {0,...,n}.

## Clean worst case: exactly n, even adaptively

The adversary starts with all bits free. Answer each edge with zero in its offset-normalized coordinates, i.e. return the answer for the all-zero assignment. The constraints then say exactly that b is constant on each connected component of the graph of issued queries, with the component of 0 fixed. After t queries the full transcript still admits at least 2^(n−t) states, even for adaptive interval choices, because the graph is fixed along this transcript and a new edge merges at most two components. Hence n queries are necessary. Singletons attain n. This improves the elementary log_3(2^n) bound for binary shores.

## Fixed noisy budget: the exact edge cut

For two assignments b,b', let h=b−b'. A read changes precisely when its endpoints have different h values. Thus the distance of their reply words is at least the graph edge connectivity λ, zero for a disconnected bank. Conversely take a minimum cut, choose the shore omitting 0, and compare its indicator assignment with all zero. These words differ in exactly λ positions. Therefore for e silently wrong reports and s announced erasures, exact recovery iff λ≥2e+s+1. This certificate uses the original binary inputs for both extremizers, not merely relaxed integer potentials.

Consequences for n+1 vertices and no repeated graph edge:

- No faults: n reads, a tree.
- One erasure: n+1 reads for n≥2, a cycle; minimum degree is at least two.
- One wrong answer: ceil(3(n+1)/2) reads for n≥3. The degree lower bound is attained as follows. For even m=n+1 use C_m plus its antipodal matching. Any cut that uses only two cycle edges is a cyclic interval cut, whose shorter shore has an antipodal edge leaving it; any other cut already crosses at least four cycle edges. For odd m≥5, contract one cycle edge of the same construction on m+1 vertices. Contraction preserves the cut bound, and no parallel edges arise since the even graph on at least six vertices is triangle-free. It leaves 3(m+1)/2−1=ceil(3m/2) edges. Each physical edge corresponds to a distinct interval probe, using a fixed gap as anchor.

## Archive transfer: three lenses

- [Prescribed lifted endpoint in a binary Cayley graph](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/shannon_binary_cayley_prescribed_lift_direction_budget_20261211.md) prices the named lift rather than just its projection. Here a ternary reply alphabet alone badly underprices the all-equal transcript.
- [Tournament deletion-response ordered-join Gram compiler](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/01-canon/theorems/THM-3324-tournament-deletion-response-gram-ordered-join-compiler.md) separates the two signed channels before composing factors. The span compiler likewise needs entering/exiting signs, not an unsigned count of how many arcs were cut.
- [Staggered Gilbreath loss endpoint graph](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/gilbreath-staggered-loss-endpoint-graph.md) uses a terminal cut for a single linear contrast with unrestricted potentials. Here all binary shore states are recovered, and every cut witness is a physical binary tape.
