# One missing edge report: exact round gaps on cycles and Petersen

**PROVED** in a shared physical edge-read model, with no wrong reports. Vertices are rival hypotheses. The center is all zeros, and rival v has ones exactly on its incident edges. Once-only queries name actual edges. Allow one located erased report and only ask center versus any rival. On a live one, declare rival. On the all-zero input, an edge set excludes all rivals exactly when its live part covers every vertex. Thus the worst transcript reduces to adversarial online edge cover, with no parity oracle or reread. This is not an assertion about the previously studied literal Collatz flags.

| Board | Fixed | Two batches | Full feedback |
|---|---:|---:|---:|
| C₃ | 3 | 3 | 3 |
| C₅ | 5 | 4 | 4 |
| C_(2k+1), k≥3 | 2k+1 | k+3 | k+2 |
| C_(2k), k≥2 | 2k | k+2 | k+2 |
| Petersen | 10 | 7 | 7 |

## The even case, on any simple graph

If the graph has 2k vertices, minimum degree at least two, and a perfect matching, then feedback and two batches both cost k+2. Open on a perfect matching. If one edge is erased, its two endpoints each have a spare incident edge; query both together. For the lower bound follow the all-live zero transcript to its first completed edge cover. If it takes more than k+1 queries the lower bound already holds. If it takes k+1, erase its final query and leave an uncovered vertex at the budget limit. If it takes k, its edges form a perfect matching. Erase its final edge. The uncovered endpoints cannot both be covered by any other single edge, by simplicity. This eliminates k+1 queries even with unrestricted feedback.

Every fixed menu must give each vertex at least two incident queried edges. On a cycle this forces all edges. On Petersen it costs at least ten by incidence count and is attained by its two disjoint pentagons; the five spokes are a perfect matching. This uses the literal [Moore-cycle/Petersen geometry](https://github.com/eliottcassidy2000/math/blob/c6f6a64bb1d33220a6264dd26953067284f6bd99/research/moore-cycle-to-petersen-one-fault-cut-checks.md), with a different read and fault model.

## Odd cycles: polarity is absent, but a round gap remains

Write n=2k+1. At least k+1 live reads are needed, so erasing the first query gives the k+2 lower bound. For the upper bound read one edge. If erased, cover the remaining odd path with k+1 live edges. Otherwise the uncovered vertices are an odd path. Repeatedly pair off its first two vertices by querying their connecting edge. If this edge is erased, cover the first vertex with the boundary edge to the already covered region, then cover the remaining even path by a matching. This costs exactly the ordinary number of remaining live edges plus the one erased query. If a single vertex is left, query either boundary edge, and the other if needed.

For two batches, an opening of k+1 edges covering every vertex leaves at most two uncovered endpoints after an erasure, each with an available other edge. This proves k+3 as an upper bound. To get at most k+2 for k≥3, let p denote the opening size. When the opening has no erasure, each uncovered vertex must have *both* incident edges in the second batch, because that batch can still suffer the erasure.

- If p≤k−1, the opening leaves at least 2(k−p)+1 vertices uncovered. Their incident edges number at least one more than their size whenever p>0, so the cost is at least 2k+2−p≥k+3. If p=0, all 2k+1 flags are necessary and exceed k+2.
- If p=k, the all-live branch requires at most two more queries, so exactly one vertex is uncovered and the opening is a matching. At most two matching edges touch the neighborhood of that uncovered vertex. Erase one of the other matching edges. The uncovered singleton and both erased endpoints now require three distinct queries: no available edge connects two of these three vertices.
- If p=k+1, the opening must cover all vertices (a surviving erasure in the final batch precludes a single rescue for an uncovered vertex). Its components are one two-edge path and k−1 isolated selected edges. Erase one isolated edge; two different rescue edges are needed.
- If p=k+2 there is no rescue budget, and a fault-tolerant fixed menu on this cycle requires all 2k+1 edges.

For C₅ use a two-edge matching in the opening. With no erasure query both edges incident to its uncovered singleton. If either matching edge is erased, the singleton neighbors one of its two endpoints, so two live edges suffice to cover all three. C₃ can simply read all three edges.

Physically disjoint petals have a different [shared-core round law](https://github.com/eliottcassidy2000/math/blob/29af630294acc6b065bf6874abc710459bc3450a/research/ramanujan-sunflower-shared-core-exact-sequential-round-threshold.md). Here flags are only locally shared, so a single erasure produces a round gap on every odd cycle of length at least seven, while the degree-three Petersen board has no such gap. None of these read costs is a prime-packet or Collatz result.
