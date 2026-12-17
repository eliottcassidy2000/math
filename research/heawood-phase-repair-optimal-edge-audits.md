# Heawood phase repair: 18 adaptive edge reads, 21 fixed

The [integral saturation calculation](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) identifies all fractional edge assignments compatible with zero hexagon sums modulo 1. They are x_e=(1/2)c_e+k/3 mod 1, with c a vertex cut and k∈{0,1,2}. Here **only** the zero-mod-1 data are known: knowing the full numerical real hexagon sums would already determine the edge assignment. An extra physical edge probe reads x_e modulo 1, so one read supplies c_e and a copy of k. An invalid sixth-lattice reading can be mapped to any sixth-lattice symbol, which does not increase the number of faulty reads.

The exact fixed physical budgets are 13 without faults, 14 for one erasure, and 21 for one wrong report. With feedback and one wrong report, the exact worst-case budget is **18**. Faults may affect repetitions and can change both components of a report.

## Fixed edge banks

For fixed k, the distance between two phase records equals the size of a cut in the observed edge multigraph, counting repeated observations. To correct t errors the minimum such cut must be at least 2t+1, and to correct one erasure it must be at least two. A difference in k changes every read regardless of c, so the ternary part costs nothing extra at these budgets. Connectivity gives the clean spanning-tree bound 13, also proved in the [joint Petersen–Heawood note](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md). Summing singleton cut sizes gives the lower bounds 14 and 21. A Hamiltonian cycle supplies the former. The whole Heawood graph has edge-connectivity three and supplies the latter. For a finite verification use vertices 0,…,13, edges (i,7+((i+d) mod 7)) for i=0,…,6 and d∈{0,1,3}. For the 8191 nonempty subsets of 0,…,12 the minimum crossing count is 3 (14 subsets attain it). One Hamiltonian cycle in these labels is 0,7,4,11,1,8,5,12,2,9,6,13,3,10,0.

## The 15+3 adaptive audit

Read the following theta subgraph first, comprising three paths from vertex 0 to vertex 9:
    
    A: 0 — 7 — 4 — 11 — 1 — 9
    B: 0 — 8 — 5 — 12 — 2 — 9
    C: 0 — 10 — 3 — 13 — 6 — 9

The paths span all 14 vertices, have five edges each, and have disjoint interiors. The majority of the 15 ternary readings gives k. Now compute the three binary path parities. If they agree, the binary readings are all correct and recover the cut. If not, the exceptional path contains the unique wrong binary report; the error has been spent. Its five edges are the five candidates, indexed from zero at vertex 0.

First reread edge zero on that path. If it was not the fault, distinguish candidates {1,2} from {3,4} using one chord: (3,11) for A, (4,12) for B, or (5,13) for C. Indeed compare each chord's reading to its predicted cut value under the provisional correction at edge zero. Relative to that provisional cut, the true cut toggles exactly the interior vertices between edge zero and the true fault. In each listed chord exactly one endpoint is internal to the exceptional path, at vertex position 3 counting vertex 0 as position zero. Thus the prediction flips precisely for candidates 3 and 4. One final clean reread distinguishes the two remaining candidates. This is at most three additional probes. A ternary-only fault has no effect on the path parities and is already handled by majority.

For the lower bound, fix k and allow the adversary only binary flips. A depth-N adaptive binary protocol has at most 2^N transcripts. Pad earlier stops to depth N. For each of the 2^13 cuts, its no-fault transcript and the N transcripts with one binary flip occupy N+1 distinct leaves (the first divergence has a different position). Different cuts cannot share a leaf. At N=17, 2^13·18>2^17, so 18 is necessary. This is the graphic counterpart of the [Gilbreath full-period audit](https://github.com/eliottcassidy2000/abstract-structures/blob/b717aef3a174fb69cd248568e24798bae6344822/concepts/exact-vs-noisy-traces/gilbreath-parity-trace-arbitrary-fault-fixed-bank.md): the first syndrome puts the fault in a block, but geometric chords realize useful group tests that a physical repeat alone cannot perform. No arithmetic cancellation is inferred.
