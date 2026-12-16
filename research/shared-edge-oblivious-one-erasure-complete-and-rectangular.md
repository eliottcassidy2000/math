# A randomized one-erasure law for complete and rectangular edge banks

As in the [rectangular feedback law](https://github.com/eliottcassidy2000/math/blob/42ff8fa4d37369e50970718dfd068c948142f126/research/heraclitus_shared_edge_rectangular_erasure_rectangle_thresholds.md), a physical edge queries its two endpoint rivals together. The task is all-zero center versus any rival; one missing reply is located, and the input and erased edge are fixed before the reader's private coins. The exact worst-input expected costs, with zero probability of error, are:

| Carrier | Exact cost |
|---|---:|
| K(a,b), 2≤a<b | b + 1/a |
| K(a,a), a≥2 | a + (a+1)/a² |
| K_(2k+1), k≥1 | k+1 + (k+1)/binom(2k+1,2) |
| K_(2k), k≥2 | k + (k+1)/binom(2k,2) |

A square costs exactly **1/a²** above the uniformly normalized nonsquare surcharge. The witness is the sole missing contact after the last live matching pair. The parity distinction in the complete graph is the same phenomenon as in the [worst-transcript threshold](https://github.com/eliottcassidy2000/math/blob/a25314aeb2a85fab69b82d1a9c0cddeddb92d83f/research/shared-edge-erasures-complete-graph-triangular-budget.md), but now its price is weighted by the probability of hitting that final contact.

## Lower bound by one distribution

Let N be the number of edges and c the ordinary edge-cover number. Use the center and erase one uniformly random physical edge. For a deterministic tree let L be the number of reads along its clean zero transcript. An erased edge outside that transcript leaves cost L; an erased edge in it forces at least c live reads and the lost one. Consequently the expectation is at least (1−L/N)L+(L/N)(c+1). If L≥c+1 this is at least c+1, which exceeds all the claimed values. Otherwise L=c, and the bound becomes c+c/N.

When the graph is a square or complete even graph, any clean c-edge cover is a perfect matching. Erasing its *last* contact leaves its two endpoints uncovered. In a simple graph no other single physical edge covers both, so this event costs at least c+2, adding another 1/N to the distributional bound. The argument applies to each deterministic tree in a private random mixture.

## Attainment with physical reads

Use a uniformly random relabeling of a fixed clean schedule via carrier automorphisms (independent shore permutations in the rectangle). Each fixed erased edge then falls uniformly on the schedule or off it. On any rival input, stopping at the first live one cannot cost more than on the center with the same query permutation and erased physical edge.

* In K(a,b), start with a matching saturating the smaller shore, then cover the remaining vertices of the larger shore singly. If an erasure strikes during the matching, the remaining square or rectangle has its one used erased edge missing. It still has a smaller-shore-saturating matching unless it is literally a 1×1 square. In a strict rectangle with residual smaller shore size one, its larger shore still has at least two available vertices. After the matching, use any unread incident edge for each remaining larger-shore vertex. No contact apart from the diagnosed erasure has been used on an uncovered right vertex. The 1×1 case instead takes two crossing reads to already covered vertices.
* In K_(2k), match off pairs until the erasure. A complete even remainder of order at least four minus one edge still has a perfect matching. A lost last pair requires one fresh edge for each endpoint.
* In K_(2k+1), pair until one vertex remains and then read an incident edge. If a matching edge is erased, the uncovered odd graph has a near-perfect matching that avoids it; a remaining singleton uses one fresh incident edge. If the singleton read itself is erased, use another incident edge. Neither event needs an extra *live* read.

The feasible bounds are follow-up results for the stated physical-edge oracle, not pooled parity reads, literal Collatz products, or evidence of Collatz descent. They need exactly one obliviously placed erasure; an online erasure adversary may always strike the final matching contact.
