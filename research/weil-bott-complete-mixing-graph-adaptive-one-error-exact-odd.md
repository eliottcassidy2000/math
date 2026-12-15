# Adaptive one-error probing on the complete mixing graph: the exact odd answer

Use the model and even-order theorem in [the preceding complete-mixing note](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md). The unknown is a named graph on K_n, with a specified feasible odd boundary. Individual edge probes are adaptive, repetitions are permitted, and at most one answer is false. No arithmetic mixing lift is recovered by these probes beyond that graph.

For odd n=2m+1 the exact worst-case budget is
```
n=3:       3
n=5,7,9:   binom(n,2)−m+2
n≥11 odd:  binom(n,2)−m+1 .
```
In particular the one-probe gap closes differently at small and large odd order. A path reservation, rather than a matching reservation, attains the lower bound at n≥11.

## First read the complement of a spanning path

Put E=binom(n,2). Reserve an ordered spanning path P and query all E−2m chords, once each. For the received chord values and the known odd boundary, there is exactly one filling x of the path edges: the difference boundary has even total and the incidence map of a tree is an isomorphism onto such boundaries over F₂.

Normalize every subsequent path answer by XOR with the corresponding bit of x. If the chord readout was truthful, the true normalized path is empty and there may still be one false path response. Otherwise one chord cd was misread and the true graph is obtained from x by toggling that chord and the path between c and d. The normalized path is then a contiguous interval of at least **two edges**, and every subsequent response is true. These are the only cases. The omitted path is what makes the syndrome a physical interval instead of an unnamed boundary pair.

## Cut the marked path; use binary search only after a hit

On the path, perform the following cut-edge queries, stopping the list as soon as a normalized response is 1.

1. First cut the path into segments of **3 and 2(m−1)** vertices.
2. In the even segment peel off two vertices at a time, with successive cuts, until only a pair is left.
3. Finally cut the three-vertex segment into a singleton and a pair.

There are m cuts in all. If every answer is 0, a true interval would avoid all cuts and have to fit inside a final segment of at most two vertices. That cannot be a chord interval. Thus x is correct, even if a lie was available.

If the first 1 is at a cut splitting its current segment into a and b vertices, earlier zero cuts confine a possible true interval to that segment. Either a chord error produced an interval crossing the cut, or the true interval is empty and the cut answer itself was the lie. **Both cases have spent their lie**, so further reads are now truthful. Use point-membership probes on the left half to binary-search the left endpoint, and on the right half to binary-search the right endpoint; each is a monotone boundary. In the empty case, assign each inferred endpoint to the vertex nearest the cut on its side. All comparisons give precisely that pair. But that pair has distance one in P, so it cannot encode a chord error and must mean empty. Distinguishing the two endpoints, including this sentinel pair, costs at most ceil(log₂ a)+ceil(log₂ b) probes. This is a search bound for the actual named edge menu, not merely a count of hypotheses.

The total residual budget is m+1. After the first cut, the requirement is 2+ceil(log₂(2m−2))≤m for m≥5. At a subsequent peel, write s for m minus the number of cuts already taken. Its two sizes are 2 and 2s, and the requirement is 1+ceil(log₂(2s))≤s+1 for s≥1. At the last cut, 1+2 costs one remaining read. Thus every transcript stops by E−2m+(m+1)=E−m+1. Notice that the cuts cannot all be replaced by a single multiset of ranks: the known end facing the first hit determines which comparisons remain valid.

## Lower bounds

The general lower bound E−m+1 is from the [truthful-prefix forest argument](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md). Briefly, when at most one read remains on a truthful transcript, every cycle must have accumulated query multiplicity at least two. Unqueried edges form a forest. For each component of size s, all non-tree edges inside it must have two reads, and all edges between components have at least one. The resulting cost is at least E+sum_s[binom(s,2)−2(s−1)]≥E−m; a component saves one only at size two or three. This excludes a total of E−m or fewer.

For n=5,7,9 the elementary one-lie counting bound is stronger, extending the [K5 observation](https://github.com/eliottcassidy2000/math/blob/101f8e152804341ce0d0d1420575dda07b5c7ac2/research/tetrahedral-mixing-adaptive-six-lie-budgets.md). A depth-K strategy may be padded to K, and each feasible graph generates K+1 distinct transcripts (no lie or a lie on any one read). The first deviating read distinguishes each such transcript, including under adaptivity. Those transcript sets must be disjoint for different graphs, so (K+1)·2^(E−2m)≤2^K. At K=E−m+1 it requires E−m+2≤2^(m+1); the comparisons are 10>8, 20>16, 34>32. The earlier matching construction gives the matching upper bound E−m+2. For n=3 there is a single unknown cycle bit, and three reads of one edge are necessary and sufficient.

## The same upper bound works in every Hamilton-path host

The path protocol actually does **not** use completeness. In any fixed host on n vertices with a known spanning path, query only its existing off-path edges first. A single false chord response still produces either the same one interval, or no interval with one lie available. A decoded interval that would name a nonexistent chord is simply not a possible input to the procedure. Consequently for odd n≥11 the very same upper bound E(host)−floor(n/2)+1 holds, no matter which other chords are missing. The complete-host lower bound does not automatically transfer. This gives an independent path-first realization of the [concurrent odd-order complete-host result](https://github.com/eliottcassidy2000/math/blob/5ad8a5f1e46bb0b3df98fca32a5a13c6bd65e2bb/research/ramanujan_odd_complete_mixing_graph_minimax_one_lie.md), which instead reads cuts and locates their affected endpoints. Holding a path fixed also gives a cut-based verification task on noncomplete comparison supports of the kind used in the [dyadic Gilbreath prism](https://github.com/eliottcassidy2000/math/blob/6bb71ab5f419f67f16418031c312e53f8f522fba/research/gilbreath-dyadic-comparison-prism-one-error.md); the unknowns and query types in that reconstruction are different.
