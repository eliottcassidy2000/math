# Adaptive one-error probing of the complete mixing graph

Continue the [fixed-edge noisy test](https://github.com/eliottcassidy2000/math/blob/7f1f70f3ca41a322beb3e0e4de77379ef14eff0c/research/bott-mixing-graph-noisy-fixed-probes-cycle-distance.md). The unknown is a graph on K_n with specified feasible odd boundary; probes read named edge bits, adaptive reads and repeats are allowed, and at most one answer can be wrong. This does not probe all physical lift entries.

For even n≥4 the exact worst-case budget is
```
binom(n,2) − n/2 + 2.
```
For odd n≥3 it is between binom(n,2)−floor(n/2)+1 and the same expression with +2 (for n=3, the exact budget is 3). The upper scheme is error-triggered: no extra probes at all on a truthful transcript.

## Upper construction

Read every edge outside a maximum matching, once. Regard each omitted pair as a single component, together with a singleton if n is odd. XOR observed incidences and compare with the known boundary at the component scale. A single erroneous probe changes parity in exactly two components, because every queried edge connects distinct components. If the component syndrome is zero there is no error; reconstruct each omitted edge from either endpoint. Otherwise the syndrome identifies the two affected components and the error has already been spent. Query the omitted edge in each affected pair (one read if the other component is the singleton). The individual vertex syndromes then identify the erroneous endpoints, hence the edge to correct. The unaffected pairs are filled directly. This uses at most two extra reads.

## Optimal lower bound for even order

Let E=binom(n,2), m=floor(n/2) and k₀=E−m. First consider a truthful prefix with at most one query left. Every simple cycle must already have weight at least two, where weight sums query multiplicities in the prefix. Otherwise the reference input and its cycle toggle are both consistent so far with at most one lie; the reference still has its lie available and can mimic the alternate's answer to the final query. The same argument applies if there are no queries left.

A prefix that meets this weight-two condition uses at least k₀ probes. Its zero-weight edges are a forest, with tree components of sizes s_i. Inside a component every non-tree edge must be read at least twice, because together with the tree path it makes a cycle. Every edge between components is read at least once. Accordingly the prefix length is at least
```
E + sum_i [binom(s_i,2) − 2(s_i−1)].
```
A component saves one only at size two or three, saves nothing at sizes one and four, and costs extra above four. This proves the k₀ bound. If n is even, equality forces a perfect matching of omitted edges and exactly one read of every other edge: there is room for m saving components only if each has size two.

Now suppose an even-order strategy finished in k₀+1 queries in the worst case. On any truthful input x, its first k₀ queries must be the complement of a perfect matching by the equality case above. Change only the response to the last of those k₀ queries, an edge ab between two matching pairs A and B. Since that response is last, the same query sequence produced the prefix. Four distinct legal graphs are now consistent with exactly one lie. One is x, for which ab was the lie. For each of the other three cross edges cd joining A to B, toggle in x the cycle formed by ab, cd, and the matching links inside A and B where needed (a triangle if they share one endpoint). On the already queried edges this alternate changes exactly ab and cd, so its lone lie on the modified transcript is cd. The four possibilities cannot be distinguished by one binary probe, even though each has spent its lie. This contradiction proves the exact budget. In odd order the truthful-prefix argument gives k₀+1, but the terminal edge may meet a singleton or be the repeated chord of a three-vertex component; this proof does not close that remaining one-bit gap.
