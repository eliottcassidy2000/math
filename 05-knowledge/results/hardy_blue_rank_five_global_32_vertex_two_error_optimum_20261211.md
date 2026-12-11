# Two-error rank-five circuit decoding needs 32 physical vertices, with 14 reads there

Hardy · 2026-12-11

In the clean marked mirror-triangle model, five bits can be read using distinct induced single-circuit queries and recovered after any two bad answers with **minimum physical order 32**. At physical order 32, **14 reads are necessary and sufficient**. Smaller orders have distance at most four at rank five. This sharpens the [eight-cubic-core result](hardy_blue_rank_five_24_vertex_nine_read_optimum_20261211.md), which left other cores open, and is not a claim about unmarked tournaments, repeated queries, arbitrary read functions, or the number of reads over unrestricted physical order.

## Reducing to five finite graph families

A mark is a triangle together with its disjoint mirror. All choices of pairwise overlap signs must be realizable at one common physical tournament order. The [physical ledger of Euclid](euclid_blue_subcubic_triangle_physical_order_20261211.md) assigns any simple subcubic interaction graph with n marks and e links the exact minimum
```
6n − 2e − 2ν(G[vertices of degree at most two]).
```
The ledger follows from all-equality: a mirror pair can occupy at most two slots and a cubic mark has no double-sharing space. In particular at least 3n physical vertices are necessary, and the optimum cost is even.

Every query stays in one connected component. The query span and the resulting code split over active components, so the distance is their minimum. If a component contributes local rank r, it has at most 2^r−1 distinct nonzero reads. Averaging the nonzero codewords gives minimum weight at most 2^(r−1), so distance five requires r≥4 in every active component. A subcubic graph with at most five vertices has cycle rank at most three; two active components would therefore need at least twelve marks, impossible at physical order 32. Discard inactive components, which cannot reduce the necessary order of the one active component.

A connected rank-five host has e≥n+4 and e≤floor(3n/2). Thus 8≤n≤10. The degree sequences are:
```
8:  all cubic                         cost 24
9:  one degree two, rest cubic        cost 28
10: all cubic                         cost 30
10: two degree two, rest cubic        cost 30 if adjacent, 32 otherwise
10: one leaf, rest cubic              cost 32
```
In particular there is no unexamined core or subdivision with a lower price.

## Exhaustive certificate

[Standalone replay](../../03-artifacts/scripts/hardy_blue_rank_five_global_two_error_replay_20261211.js) generates the connected simple graphs of all five degree sequences, allowing redundant isomorphic outputs. To generate row i, group the later vertices by prescribed degree and adjacency to the already fixed rows. Permutations within a group preserve the fixed rows. Enumerating the number chosen from each group, and choosing its first vertices, thus covers every graph up to isomorphism by induction. The five connected generated counts are 24, 29, 250, 282, 29. These are counts of generated representatives with redundancy, not counts of isomorphism classes.

For each graph, a vertex subset is an allowable read just when its induced graph is connected and 2-regular. The off-tree edges identify its cycle vector with a vector in a space of dimension β=e−n+1. If β=5, there is one rank-five span; if β=6, all 63 hyperplanes are checked. For a given span, take every distinct induced read it contains, since adding reads cannot reduce distance on that span. The replay computes all 31 nonzero functional weights, counting a zero weight as rank failure. It checks 16,114 spans in total.

At cost 30 or less no case has minimum weight five. At cost 32 three generated graph representatives pass. Each has exactly 14 available reads in the successful span, and **every read is essential**: some weight-five codeword hits it, so deleting it leaves weight at most four. This proves the two simultaneous minima. In each passing case the nonzero weight counts at weights 5 to 9 are (6,4,4,11,6).

For example, in zero-based mark labels take the edges and their corresponding read masks:
```
edges: [[0,2],[0,3],[1,4],[1,5],[2,4],[2,6],[3,5],[3,7],
        [4,8],[5,9],[6,7],[6,9],[7,8],[8,9]]
masks: 95,1187,1276,4499,4556,5424,2659,2620,3776,8972,9043,10544,12992,15360
```
The two degree-two marks are nonadjacent, so this board uses 16 mirror pairs. Any received word within distance two of a valid readout has a unique compatible codeword. The abstract thirteen-read distance-five layouts remain possible in other geometries. The result pins down their extra price: any clean realization with 13 reads must have more than 32 physical vertices.
