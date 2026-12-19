# All binary perfect-matching pooling collisions, at every even order

[Euler's size-three S6 result](https://github.com/eliottcassidy2000/math/blob/9b43c4222086ae95d1dd6bc14f9978e35303c100/research/euler-wheel-s6-two-probe-pooled-collision.md) starts with a binary bank on the duads (edges) of six sites and reads the sum on each perfect matching. The [six-hole integral repair](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md) identifies the extra half-integral direction. Here is the full classification for binary banks on **any 2r sites, r≥3**. This is a statement about pooled matching counts, not a Gilbreath payment bound.

**Theorem.** Two distinct simple edge sets give the same list of named perfect-matching totals if and only if one is obtained from the other by exactly one of two moves:

1. **Swap the two exterior stars.** A vertex has all 2r−2 outside spokes and another has none, ignoring their mutual edge. Transfer all those spokes to the other vertex, leaving every other edge alone.
2. **Exchange the two internal cliques.** An r-set is complete and its complementary r-set independent. Make the former independent and the latter complete, leaving every cross edge alone.

The moves exchange respectively 2r−2 and binom(r,2) edges. In particular the first possible pooled collision of two k-edge banks is at k = min(2r−2, binom(r,2)). At six sites this is three, at eight the two mechanisms tie at six, and above eight the spoke exchange gives the first collision.

The largest fiber has exactly **2r banks**. Its only forms, up to complement, are the fiber of a complete graph on 2r−1 sites plus an isolate, and the fibers of the following split graph: one isolate; r−1 universal vertices in the remaining graph; and r independent vertices making up the rest. Thus there are exactly **2 + 2 binom(2r−1,r−1)** maximum fibers on named sites. At six, the number is 22. Neither move depends on the exceptional S6 automorphism, which supplies one way of seeing these reads at size six.

## Proof of the two moves

Let w be the entrywise difference of distinct banks. Comparing two matchings identical outside four vertices gives every quadrilateral relation w(ij)+w(kl)=w(ik)+w(jl). As in Euler's argument this gives w(ij)=c_i+c_j with sum(c)=0. Conversely every such difference vanishes on each matching. Since all w are integers, all c_i have a common fractional part, either 0 or 1/2. Also twice any c_i is w(ij)+w(ik)−w(jk); it lies in [−3,3].

If the c_i are integral, each is −1, 0, or 1. At most one is 1 and one is −1, since two of the same sign violate |w|≤1. Since the sum is zero and w is nonzero, there is precisely one of each. This is the exterior-star exchange. If the c_i are half-integral, +3/2 would force every other c_i≤−1/2, contradicting sum zero for 2r≥6. The negative case is identical. Therefore all are ±1/2 with equal counts, giving the internal-clique exchange.

Both lower thresholds are attained at the specified edge counts by the two complementary pure spoke banks or the two pure internal cliques.

## Maximum fiber

Fix a graph G. Its other fiber members are indexed *without duplication* by the valid star exchanges and split partitions: each difference has a unique c vector. Split partitions are encoded by their independent r-set B, whose complement must be a clique. Two such B cannot differ in two or more entries, since two vertices moved from one complete shore would both lie in the other independent shore. Hence the family is a clique in the Johnson graph. A pair B=C+i, B'=C+j forces any further B'' either to contain C or to lie in C+i+j; if there is a member of the latter type not containing C, no new point outside C+i+j can occur. Thus a family of t-sets on N points with these adjacencies has size at most max(N−t+1,t+1).

If there is no valid star exchange, there are at most r+1 split partitions, so the fiber has at most r+2<2r. If there is a star exchange, complement G if necessary so that the two exchangeable vertices are not joined. Then the receiving vertex is the unique isolate, and each other possible exchanging vertex has degree 2r−2. Let k count those almost-universal vertices. There are exactly k star exchanges. The complementary case cannot coexist in the same graph, because a vertex of degree 2r−1 cannot coexist with an isolate.

If there is no split partition, size is 1+k≤2r, with equality only at the complete graph plus isolate. Otherwise every independent shore contains the isolate and avoids all k almost-universal vertices (it has size r≥3). Hence k≤r. At k=r only one split partition is possible, yielding r+2<2r. For 1≤k≤r−1 the Johnson bound for (r−1)-sets on 2r−1−k sites is max(r−k+1,r)=r. The fiber size is at most 1+k+r≤2r, with equality requiring k=r−1 and all r choices for the residual (r−1)-set among r sites. That is equivalent to the r remaining vertices being independent, giving the stated split graph. Conversely it furnishes r−1 star swaps and r clique swaps exactly.

These two families and their complements have different edge counts and are disjoint for integer r≥3. In each family every graph of a maximal fiber has the same form: exterior swaps move the isolate (or its complementary universal point); for the split construction a clique exchange makes the moved independent-shore omission the new isolate and interchanges the previous universal shore with the remaining independent vertices. The counts of labeled graphs are respectively 2r and 2r·binom(2r−1,r−1) for each form before complementation. Divide by the common maximum fiber size 2r.

## Exact size-six checksum

Over the 32,768 labeled binary banks the respective numbers of fibers with sizes 1 through 6 are
```
24526, 2510, 540, 180, 150, 22.
```
These can be replayed by generating all perfect matchings of six labels and hashing the 15 exact intersection counts for each of the 32,768 edge subsets. The maximum proof does not need enumeration. This also connects the [hidden half-integral read](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md), [the nine-step wheel example](./gilbreath-nine-unpaid-prime-steps-and-zsigmondy-innovation.md), and [a different setting with exact named pair/star pressures](./marked-permutation-towers-exact-binary-after-first-step.md): a full unweighted fiber is more constrained than an unrestricted linear kernel.
