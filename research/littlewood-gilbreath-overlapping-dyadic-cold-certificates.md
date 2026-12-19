# Overlapping dyadic Gilbreath readouts: exact joint cold probability and completion budget

For the [parallel cap-two model](https://github.com/eliottcassidy2000/math/blob/97a5b5a978a350cdd6e9a4920efc6b700040b3a3/research/littlewood-gilbreath-parallel-ring-hot-cluster-clock.md), condition on the relevant input sites being even. At dyadic depth L, each eligible hot bit is the XOR of the two endpoints at distance L. This follows from (1+w)^L=1+w^L on those even causal intervals. Distinct maximal even runs on the same tape are disjoint; the overlap question here concerns two read windows (possibly at distinct dyadic depths) cut from a common even region, or two banks evaluated on shared input sites.

Take a graph G on the input sites with an edge per observed zero XOR. A bank is cold exactly when the input bits are constant on each component. If the initial hot bits on the region are iid Bernoulli(theta), the probability of both banks being cold, with G their union, is
```
product over components C of [(1−theta)^|C| + theta^|C|].
```
Singletons contribute one. The component values remain independent conditional on the reads, with conditional hot-bit probability theta^|C| divided by the corresponding factor. Thus shared endpoints can change the probabilities even when neither bank repeats an edge. For fair seeds this reduces to 2^(-|V|+c(G)), with c(G) counting graph components including isolated sites.

## What a merged bank still needs

Let K be the edge graph for the desired larger or deeper certificate. The existing cold observations force a particular target read to be cold **iff its endpoints lie in the same component of G**. The worst-case exact number of extra target reads needed to decide whether the whole target bank is cold is
```
c(G) − c(G union K).
```
Contract G, read a spanning forest of the resulting K graph, and stop as soon as a 1 occurs. Conversely on the all-zero branch any scheme of target-edge queries must connect every contracted target component: otherwise make two still-separated vertices across an unread target edge have distinct values. This alternative passes all previous zero reads. The same lower bound holds for arbitrary extra linear reads whose outputs are evaluated on those constant-component assignments, by the rank of the projected target equations. It applies to a finite synthetic observer, not freely chosen reads of actual prime gaps.

There is a small physical witness: take six gaps between seven consecutive input slots numbered 0…6, all even with hot bits 0000100 (only slot 4 is 2). Read window [0,2] at depth 2 and window [2,6] at depth 4. Both are cold, with edges (0,2),(2,6). The combined window [0,6] at depth 4 also reads (0,4) and (1,5); (0,4) is hot. The two observations only force the equality on {0,2,6}, and two extra target reads are necessary in the worst case. So the logical issue is extra fused comparisons, not a bit escaping preservation under a rank-complete comparison.

As a probability check, conditioning on a cold first bank can only increase the chance the second bank is cold. Sequentially expose zero constraints of the second bank. The partition with the first bank present is coarser at every step. If two endpoints have already merged, they agree surely; otherwise their component sizes are each at least what they were without the first bank. For theta≤1/2, the conditional chance of zero for a component increases with its size, and the agreement probability ab+(1−a)(1−b) increases in each a,b≥1/2. Swapping the bit names covers theta≥1/2. This dependence comparison holds at a single biased entrance law, not at arbitrary correlated prime parities.
