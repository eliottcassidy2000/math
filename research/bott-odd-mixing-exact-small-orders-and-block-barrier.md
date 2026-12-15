# Odd complete mixing graphs: exact at 5, 7, 9; a block-method barrier

Extend the [one-error even theorem](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md) and the [independent K5 result](https://github.com/eliottcassidy2000/math/blob/101f8e152804341ce0d0d1420575dda07b5c7ac2/research/tetrahedral-mixing-adaptive-six-lie-budgets.md). For a specified vertex boundary, an unknown graph is a translate of the binary cycle space. One wrong edge-probe answer is allowed, with adaptive queries and repeats.

## Exact at three odd sizes

Write n=2m+1 and E=binom(n,2). The matching scheme gives E−m+2 probes. Any adaptive decision tree of depth q may be padded to depth q. Each graph then generates q+1 distinct answer strings: the honest one, and one for flipping exactly the ith answer for each i. Distinctness holds even with adaptive probes or repeats by comparing the first position where the answer differs from its honest prefix. Different graphs require disjoint sets of strings. Hence
```
2^(E−n+1) (q+1) ≤ 2^q.
```
At q=E−m+1 this would require E−m+2 ≤ 2^(m+1). It fails at m=2,3,4 (10>8, 20>16, 34>32). Thus **10, 20, 34** are exact for n=5,7,9. At n=11 this count alone stops obstructing the lower budget.

## Exact cost for a fixed singleton/pair/triple partition

First read all edges between blocks, once, and clean up adaptively by querying only edges inside the blocks (and by computation). Take s singleton blocks, p pair blocks and t triple blocks, totaling n=s+2p+3t. The first phase costs E−p−3t. Aggregate the observed incidences and subtract the known boundary, all mod 2.

- Zero block syndrome forces the exterior transcript truthful, with the lie still available. Each pair is now fixed, and each triple contributes one independent cycle bit. If t>0 this branch costs exactly 2t+1 additional probes: read each bit twice and resolve the unique possible disagreement. For the lower bound, on a truthful transcript with at most one probe left, every independent bit must have been read twice already. If one was read at most once, flipping just that bit gives an alternative graph still consistent with the prefix, and the truthful graph can spend its lie to mimic the alternative in the final probe. Thus the worst case needs at least 2t+1. For t=0 the cost is zero.
- Nonzero block syndrome identifies the two affected blocks and consumes the lie. In an affected singleton/pair/triple there are respectively 1, 2, or 6 configurations of internal edges: choose the bad endpoint in the block and then any cycle state at the resulting boundary (one cycle bit in a triple). These choices are independent across the two blocks because the cross-edge set is complete, and the other t−(affected triples) cycle bits stay independent. One edge in an affected pair or all three edges in an affected triple suffice and are necessary (two binary answers cannot distinguish six). Interleaving queries cannot help: the product state stays a product along every answer prefix, since an allowed probe reads just one block. Follow within each block an answer branch maximizing its remaining local query depth. This gives additive worst-case depth. Thus this branch costs t+d(A)+d(B), with d(singleton)=0, d(pair)=1, d(triple)=2.

The exact worst case is therefore E−p−3t plus the maximum of the displayed clean cost and the two-block cost over distinct blocks (omit an unavailable branch). In odd order n≥5 this never dips below E−floor(n/2)+2:
- t=0: s is odd. If p≥2 the two-pair error costs 2. If p=1 then s≥3 and a mixed error costs 1. If p=0 then s≥5 and all edges were already queried.
- t=1: if s≥3 the clean cost suffices; in fact s must be even, so the remaining cases are s=0 (then p≥1 and a triple–pair error costs 4) or s=2 (a triple–singleton error costs 3).
- t=2: if s≥3 the clean cost suffices; if s=1 a triple–triple error costs 6.
- t≥3: the clean cost alone leaves excess floor((s+t)/2)+1 ≥2 over E−floor(n/2).

Thus the near-perfect matching is not the only optimal scheme in this family. Replacing the singleton and a pair by a triple (s=0,t=1) ties it, but the hard branch becomes a triple–pair error. Three triples plus any number of pairs (s=0,t=3) also tie it; now clean and two-triple branches both cost seven. The [general odd upper bound](https://github.com/eliottcassidy2000/math/blob/5ad8a5f1e46bb0b3df98fca32a5a13c6bd65e2bb/research/ramanujan_odd_complete_mixing_graph_minimax_one_lie.md) reaches E−floor(n/2)+1 at n≥11 by adapting the partition itself after locating a corrupt cut. The barrier here explains why merely choosing another fixed small-block partition and optimizing its local cleanup cannot reproduce that improvement.
