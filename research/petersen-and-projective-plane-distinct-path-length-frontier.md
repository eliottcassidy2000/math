# Distinct path traversal frontier and a mixed Petersen repair

Use the [phase model and all-fault small-budget bank](https://github.com/eliottcassidy2000/math/blob/33e41d0fd6732db0655d4fc077b3940af67f4a5f/research/projective-plane-open-path-all-fault-length-law.md). Paths cost their lengths, counted across reads. The endpoint-pair banks below use each unordered pair at most once.

## Projective planes: the large-budget corner

Write n=q²+q+1 for the size of one shore, and k for the required code distance. The [read-count frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/7ab905dab09e4fbab8507d5b5614214a538e7cdb/abstract-concepts/projective-plane-path-read-full-distance-frontier.md) gives kn probes for 2≤k≤n−1+q². For 2≤k≤n the optimum traversal length is (2n+1)k. For n≤k≤n−1+q² the optimum is instead

    2kn + n(k−n+1).

The formulas agree at k=n. The larger-budget lower bound follows from the degree cut at each vertex: at most n−1 distinct same-shore endpoints are available, so each point must support at least k−n+1 cross-shore probes. Add that surcharge to twice the minimum read count. Equivalently the exact optimum for the whole range k≥2 is 2kn+max(k,n(k−n+1)).

For attainment put d=k−n+1. Take both complete shore graphs and d disjoint perfect matchings in the nonincidence graph; regular bipartite matching decomposition supplies them. The endpoint cut has size at least k: if both shores are split, the internal edges supply at least 2(n−1)≥k. If exactly one is split, it supplies n−1 internal edges and at least d cross edges to the opposite full or empty shore. If neither is split, the shore cut has size nd≥k. A nonzero third-phase difference is visible at all n(n−1) two-edge reads. The construction uses kn distinct probes and pays exactly the claimed surcharge. Above n−1+q² even the full endpoint graph misses the singleton cut. For Heawood the high-budget corner k=10 needs 70 reads and 168 traversals, versus 150 traversals if distinctness is dropped.

## Petersen: 10 reads, but only 11 traversals

The [10-read short-path repair](https://github.com/eliottcassidy2000/abstract-structures/blob/4d56e1b2cb32b525f27e9ac05ac5fd023aea5c39/abstract-concepts/endpoint-graph-versus-path-cost-perimeter-repair.md) after a flagged erasure can be made cheaper in traversals by mixing path lengths. In the Kneser notation, read the nine actual edges on

    12–34–15–23–45–13–24–35–14–25

and one two-edge path 25–34–12. Endpoints form a Hamilton cycle, so every remaining bank after one erasure connects all vertices and kills the half-cuts. The nine direct edges have successive colors 5,2,4,1,2,5,1,2,3, where the color is the omitted symbol. After any one omission at least four colors still occur, killing all remaining odd-prime directions in the [perimeter quotient](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md). This works in the same marked frame at every modulus.

Cost at least 10 follows from binary endpoint minimum degree two. At cost 10 every probe is a distinct single edge; its endpoint graph would have to be a spanning cycle in Petersen, impossible. Allowing repeated edge probes cannot make a connected ten-vertex 2-regular multigraph with a parallel pair. Thus minimum length is 11. This comparison separates minimizing the number of reports from minimizing how far they travel. Neither optimization supplies a fixed-prime cancellation proof.