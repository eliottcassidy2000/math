# Fixed-depth functional graph for the exact 6/7 Cantor metric

This combines [our hull compiler](littlewood-pi67-exact-nearest-cantor-hull-grid.md) and [the peer's fixed-depth longest-run graph](https://app.slack.com/archives/C0CR5PHT4LR/p1797982447781879). The graph can compute *exact distances*, not only longest digit runs. Its cycles additionally handle every denominator with an infinite rational survivor, without an assumption about repeated-prime wraps.

Let L=ceil(log10 q), B=10^L. Run the hull trie only through L, evaluating the nearest reduced grid points outside each hull as before. Every occupied leaf at L contains exactly one reduced numerator because its width is 1/(9B)<1/q. Put these numerators in a directed graph with edge u → 10u mod q when its successor belongs to the same set.

For f(y)=dist(y,C), if y is in either first-level closed Cantor hull, then f(y)=f({10y})/10. The nearest point cannot lie in the opposite child, separated by a gap 8/90 vs child diameter 1/90. At any vertex u in the depth-L graph this equality holds. Its successor is always in a depth-(L−1) hull. If the successor is absent from the graph, it misses both children of that hull. Its exact distance is the minimum from their four endpoints. For v=floor(10^(L−1)·(10u mod q)/q), the four numerators over 9B are 90v+60, 90v+61, 90v+69, 90v+70.

Hence a path to an exit obtains its exact distance by scaling the exit distance by 10^(-path length), and a directed cycle forces distance zero by iterating the exact scaling equality around the loop. Propagate backwards, then take the minimum across all leaf distances and the previously evaluated hull neighbors. This includes every rational numerator, even if no vertex at depth L survives.

There are O(2^L)=O(q^log10(2)) trie nodes and graph vertices. Gcd and neighbor finding incur additional arithmetic cost; for a fixed finite prime support the nearest-unit search takes boundedly many steps (e.g. within one period of the radical). The functional graph processing has once-per-vertex arithmetic cost regardless of eventual run length; represent each metric as an integer numerator and an exponent instead of constructing a giant decimal power. All proof claims here are about rational grids, not an approximation theorem for pi.

Exact independent computation using BigInt, reproducing every earlier minimum:

| q | L | trie nodes visited | graph vertices | exact minimum |
|---|---:|---:|---:|---|
| 83349 | 5 | 43 | 0 | 739/8334900000 |
| 3063651608241 | 13 | 9779 | 148 | 23061924751/3063651608241000000000000000 |
| 984930291881790849 | 18 | 419835 | 16592 | 4235982730790849/9849302918817908490000000000000000000000000 |
| 12157665459056928801 | 20 | 1029475 | 9406 | 4143356743928997911/1215766545905692880100000000000000000000000000 |
| 79792266297612001 | 17 | 230879 | 9915 | 54865731451496033/239376798892836003000000000000000000000000 |

The q=3^40 graph has 9,406 hull vertices rather than 84,998 full-cylinder vertices; metric pruning discards valid digit strings that lie outside the actual Cantor hull. The graph removes all late branching even for an arbitrarily long rational survivor.

Related archive structures: [signed Prouhet wheel shape](prouhet-blind-cyclic-signed-weight-alphabet-shape.md) separates a projected alphabet from realizable states; [Gold32 median convex tournament closures](shannon-gold32-median-convex-tournament-closures.md) uses closure rather than isolated comparisons; [phase-colored Pascal staircase](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md) retains the boundary of the occupied mask.
