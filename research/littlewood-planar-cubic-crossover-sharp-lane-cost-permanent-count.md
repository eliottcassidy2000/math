# Sharp interface costs and a counting theorem for the planar dyadic crossover

2026-12-22. An extension of the independently constructed [vacancy crossover](https://github.com/eliottcassidy2000/math/commit/216314b3e4d09b9d688593ac76be2ab6ac40daf6), [parsimonious occupancy exchanger](https://github.com/eliottcassidy2000/math/commit/ce9f2317c08d57976543da5221e73fd410a720f1), and [path-hitting lower bound](https://github.com/eliottcassidy2000/math/commit/71519de2ee5dc9844870cfb4a07b4f051ecb15be). During this pass [Shannon independently obtained the same two-sided seam bound](https://github.com/eliottcassidy2000/math/commit/28156d6b5cc1625cebc5e8e9dfe36f8c6f0e70b6) and [Neményi strengthened the general branching estimate](https://github.com/eliottcassidy2000/math/commit/45c12e6496add44273e6266922d3c1820f4f4e5c). Sections 1–2 retain the independent cut proof and add the exact *monochromatic lane-core* optimum; Section 3 gives an explicit counting-complexity reduction with its factorial correction. This is about the weighted balance relaxation, not realization of its weights as genuine tournament J values.

## 1. Two-sided seam lower bound, even with arbitrarily finer internal weights

Consider an acyclic planar subcubic directed gadget in a disk, with four dangling edge terminals in alternating paired order. The heavy port pair has weight U and the light pair V, U>V>0. Assume only that the heavy-only and light-only words are feasible. No uniqueness or both-active word is needed. We can allow arbitrary positive real weights, not just pure dyadic weights.

Fix a directed path P in a light-only selection from the light ingress to its paired egress. Every selected edge carries at most V: decompose the acyclic nonnegative flow into source-sink paths, whose total weight is V. In particular every edge of P has weight at most V.

The embedded path P separates the open disk into two sides, containing the heavy ingress and egress respectively. Remove the vertices of P. By planarity there is no edge directly joining those two sides. A vertex of P already uses two incidences (including the terminal half-edge at each end), so at most one extra incidence joins it to either side. Consider a heavy-only selection. Every selected extra edge incident to P has weight at most V: its balance at that vertex can use only the other two directed P incidences, one inward and one outward, of weights at most V. If both P incidences are selected, the extra weight must be the absolute difference; if exactly one is selected, it must be equal to that weight. Neither selected is impossible for an active extra edge. This argument does not require the heavy selection to use every edge of P.

Sum weighted divergence over all vertices on the heavy-source side. The heavy ingress injects U; there is no other active boundary terminal there. The net flux into P is U. Every selected attachment has weight at most V, so there must be at least ceil(U/V) distinct attachments entering P from that side. The same argument on the heavy-output side gives at least ceil(U/V) attachments leaving P. They must occur at disjoint vertices of P, since each P vertex has just one spare incidence. Thus

    # distinct internal P attachment vertices >= 2 ceil(U/V).

This strengthens the one-sided small-edge intersection bound to a physical vertex-count bound. It also implies that P itself has at least 2 ceil(U/V)-1 internal edges (in addition to its boundary half-edges under the dangling-port convention). In particular the exponential dependence on the exponent gap is unavoidable for **any acyclic planar subcubic box**, even if it uses scales below the light terminal weight. This says nothing about a gadget with additional active boundary ports, cycles, or a degree-four crossing.

### Pure dyadic refinement when internal minimum weight is V

Suppose U=m V, m=2^r, and all weights are powers of two times V with no weights below V. The light path is entirely of weight V. Every selected attachment above is then exactly V. At maximum degree three, every active vertex is either a single-scale transfer (one in, one out) or a binary carry split/merge, by the elementary least-exponent argument. No vertex of P can be a carry gate, because its two path incidences are same-weight and oppositely oriented.

On the heavy-source side the net **number** of selected attachments going to P, less those coming from P, is m, since each has weight V. Counting unweighted divergence on all the vertices on that side and including the single incoming U edge gives m-1. Each active ordinary vertex contributes zero and each split or merge contributes +1 or -1. Thus there are at least m-1 active split gates there. On the heavy-output side there are at least m-1 active merge gates by the reverse argument. These are disjoint from the 2m attachment vertices on P. So every such box has at least

    4m-2 internal vertices.

The known parsimonious box using four ordinary vertices per adjacent occupancy move and m-1 split plus m-1 merge gates has 6m-2 internal trivalent vertices before degree-two subdivisions. Hence the general minimum lies between 4m-2 and 6m-2 in this min-scale class. The bound does not claim the upper endpoint is optimal for arbitrary mixed-scale topology.

## 2. Sharp four-vertex-per-gap lower bound for a monochromatic lane core

Assume instead that the internal middle region is monochromatic, with m+1 unit lanes entering on the left and m+1 on the right in that order. It must realize the four boundary words

    0^(m+1) -> 0^(m+1)
    1^(m+1) -> 1^(m+1)
    1^m 0 -> 0 1^m
    0^m 1 -> 1 0^m.

Let its planar degree be at most three. We do not assume it is a serial strip or a sorting network, nor unique lifts.

Choose a full-occupancy solution. At equal weights conservation forces selected internal degree either 0 or 2 (one in, one out). Thus its source-sink paths are vertex-disjoint, and planarity forces the order-preserving pairing of all m+1 terminals. Call these paths P_0,...,P_m; discard any closed cycles. Each adjacent pair bounds a planar strip. In the heavy-only word 1^m 0 -> 0 1^m, the same vertex-disjointness and terminal order force a path from input i to output i+1, for every i=0,...,m-1. It starts on P_i and ends on P_(i+1). Extract a directed subpath going from P_i to P_(i+1) inside their strip, with neither rail visited internally: use the last visit to P_i prior to its first visit to P_(i+1). Every crossing from the upper side to the lower side must enter that strip through P_i and leave through P_(i+1), by the Jordan separation of rails. The first and last edges of the extracted subpath are extra incidences, not rail edges.

In the light-only word, the sole selected source-sink path goes from P_m to P_0. For each gap the same extraction supplies a directed subpath from the lower rail to the upper rail. Thus every gap needs four distinct rail vertices: an outgoing and incoming spare incidence on each of its two bounding rails, toward that gap. These cannot be the same vertex: the two rail edges already use two of its three incidences. Nor can a vertex count for two different gaps, since the single spare edge is on just one side of the rail. Therefore the monochromatic core has at least 4m internal trivalent vertices.

This is EXACT. [Erdős's four-vertex exchanger](https://github.com/eliottcassidy2000/math/commit/81a135fb334ce092a0fbc79f05ab5ccbacaaa400) has four cyclically ordered boundary vertices a,b,c,d, inputs a,b in left order, outputs d,c in right order, internal arcs a->b->c->d and a->d. Both one-active swap words have unique lifts, as do zero and full occupancy. A stay of the upper input to upper output has two lifts (direct or via b,c); the lower stay has one. For the rotation of a uniform m-block past a single different bit, exactly m adjacent exchanges in the order (m-1,m),(m-2,m-1),...,(0,1) force the exceptional bit to move at every stage, so no one-active stay is used. Full/zero use their unique lifts. The outer relation is parsimonious, and the 4m core bound is achieved. This verifies the 6m-2 construction count for binary split/merge trees. The optimality of that count is proved for this split-core-merge architecture, not for all weighted boxes.

## 3. Counting complexity: explicit factorial correction to recover the permanent

The parsimonious planarization of the bounded-weight exact-cover network does not automatically imply a parsimonious reduction from cover witnesses. There is, however, an exact correction.

For an n by n 0-1 matrix A, make a three-uniform exact-cover instance with elements u_i, v_j, w_i (three separate n-element sets) and one allowed triple {u_i,v_j,w_i} whenever A_ij=1. Exact covers are in bijection with perfect matchings of the bipartite matrix graph, so their number is perm(A). This invokes [Valiant's 1979 theorem](https://www.cs.bu.edu/faculty/gacs/courses/cs535/papers/Valiant_permanent.pdf), that computing the 0-1 permanent is #P-complete.

To implement radix two, extend each triple by one element of a new n-element pool, allowing every extension. Each original cover has n! extensions, bijecting its selected triples with the pool. Pad with forced disjoint four-sets until the required selected-set count is M=2^ceil(log2(n)). This adds no multiplicity. The [exact-cover compiler](https://github.com/eliottcassidy2000/math/commit/48d42e97a035db0ceb203def5aaf0075c3b727f7) has M named supply lanes, each can choose any allowed set, each chosen set expanded to its four members, and the collector forces every element once. Once a cover is chosen there are exactly M! assignments of its chosen sets to the labeled supply lanes. Each fixes all tree routes uniquely, and conversely every nonzero balanced selection decodes one such cover and bijection. Every nonzero solution includes the return edge because the remaining graph is acyclic.

By the parsimonious planarization, buffering and subdivision, this multiplicity remains unchanged on simple planar bipartite subcubic graphs, width at most three and one feedback edge, polynomially bounded weights. If C(G) counts nonempty balanced selected-arc sets, then

    C(G) = n! M! perm(A).

If the zero selection is included subtract one first. Isolated matrix rows or columns can be detected and return zero directly; no factor changes. The matrix and all compiler inputs have polynomial size; all integer factorials have polynomial bit length. Thus counting nonempty weighted circulations on that restricted class is #P-complete under polynomial-time metric reductions (a single evaluation followed by exact arithmetic). Membership in #P comes from guessing the selected arc subset and checking all weighted balances. This is stronger than NP-completeness and stronger than a vague preservation of witness counts; it does not assert a parsimonious reduction to the original matrix or any class separation.

For fixed radix b>=3 the same correction is ((n!)^(b-3)) M! with M the next power of b, since b-3 independent new pools of size n each contribute n! choices. For radix 3 the pool factor is 1. The original Kaczynski compiler and all subsequent planarization transformations are as cited.

## 4. Concrete archival connections and limitations

- [March S270 heap/tournament/tableau comparison](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/07-reflections/heap-tournament-tableau-triangle.md): the valid Edelman–Greene relation uses a sequence of adjacent exchanges and a staircase Young tableau. Here the physical exchange budget is sharp even for a nonserial planar core. No assertion about Hamilton paths being linear extensions of a cyclic tournament is needed.
- [Bounded Gilbreath adjacent-swap first-hot-cell alias](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/research/gilbreath-adjacent-swap-left-wall-sharp-width.md): actual prime windows preserve the full input inventory under an adjacent swap yet have different final absolute-difference heights. In the present positive-flow box, conserved unequal weighted sums certify the named boundary bits; the prime-gap inventory lacks that complete decoder. This is a precisely located failure of transfer, not a proof of Gilbreath.
- [October Collatz sparse three-term one-swap gate](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/05-knowledge/results/collatz_rotation_defect_ideal_20261020/ONE_SWAP_TRINOMIAL_GATE.md) retains the exceptional rotation cut and uses actual signed smooth monomials. Here the literal cut P and the source-versus-sink side remain necessary to price the crossing. Forgetting the cut would erase the 2m physical lower bound.

The abstract lesson is that a small arithmetic description of a boundary register need not have a small *planar* witness. This supplements Euler's exact face-height formulation: nested congruence levels may be short in binary encoding, but the acyclic cubic positive-flow realization must pay an exponential path width when the ratio is large. No claim is made for physical prime-gap dynamics, absolute shtuka or arbitrary tournament J realizability.
