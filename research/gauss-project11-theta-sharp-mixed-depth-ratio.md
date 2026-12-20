# Sharp theta price of enforcing one potential: 8/7

In the [mixed-precision selector model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6f582d67f7704b6eabfa48ebf9cfd1f6be751b71/research/euclid-project11-theta-minimal-mixed-depth-obstruction.md), for a weighted theta graph, any DVR, any positive digit prices, any labels and any read depth, the common-potential cost is at most **8/7** times the independently optimized layer cost. The constant is attained at every even specialization depth compatible with half-depth branching (in particular depth two, by Euclid's example). Subdividing preserves the ratio and allows arbitrary girth.

For three internally disjoint terminal paths, collapse each to its signed total and the least edge price along it, as in Euclid's lemma. The common cost is then the total weight per layer minus the maximum matched weight over a single branch of the residue trie; the separate cost instead subtracts the maximum at each layer independently. Stems shared by all three totals cost zero and can be dropped. If all three split at once, or if two never split, there is one maximizing branch and no gap.

Otherwise, let a,b be the prices of the two paths sharing the first s positive layers after the common stem, let c be the third price, and let n be the remaining number of layers (inclusive of the first two-way split). Write A=a+b, m=max(a,b). The only case with a gap is m<c<A. The independent cost is sc+nA and the extra common cost is exactly
```
 min{s(A−c), n(c−m)}.
```
Divide all prices by A and put t=s/(s+n). The ratio minus one is at most
```
 min{t(1−c), (1−t)(c−1/2)} / [tc+1−t]
```
because m≥1/2. For fixed t the first fraction decreases with c and the second increases, so their minimum is largest where they agree, c=(1+t)/2. The total ratio there is 2/(2−t+t²), at most 8/7, with equality only when t=1/2. Equality therefore needs equal pair prices a=b, third price c=3a/2, and the pair split at the midpoint of the active layers. For any residue characteristic, totals (0, π^s, 1) at depth 2s and prices (2,2,3) attain it.

## Exact graph boundary

A finite undirected graph has equality of the two costs for **every** labeling, depth and choice of positive prices if and only if it is a cactus. Sufficiency is Euclid's cyclewise construction. For necessity take a theta subgraph (two simple cycles sharing an edge give one: keep one cycle and a path of the other outside it between successive meeting vertices). Give its three paths the depth-two extremal prices and totals. Give each edge outside the theta a small positive price, with twice their total below 1. The common minimum is at least 8 from the theta alone; the separate minimum is at most 7 plus twice the outside total, by extending each independently optimized theta potential arbitrarily at the other vertices. This gives a strict gap. If integer prices are desired, scale the theta prices before using price one off it.

This is a sharp finite comparison for the selector model, not a claim about descent in the source Lean proof.
