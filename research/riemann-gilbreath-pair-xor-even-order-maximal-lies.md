# At maximal noise, an even pair-XOR bank can omit one shore matching

Continue the [odd-order formula](https://github.com/eliottcassidy2000/math/blob/154449c665c8bbfffc25874015836fa2d24021fe/research/gilbreath-pair-xor-arbitrary-lies-exact-odd-order.md). Let the two nonempty mask shores have even sizes s≤t, with N=s+t. The total parity is trusted, and the physical bank uses distinct unordered pairs. A relevant cut meets both shores oddly. For e lies and a flagged erasures the threshold is k=2e+a+1. Assume the fixed-bank model from the linked work.

**Exact high-noise budget.** The largest pure lie budget possible is e=N−3. At this value the exact number of pairs is
```
binomial(N,2) − t/2.
```
Delete a perfect matching entirely within the larger shore. If the demand rises from k=2N−5 to k=2N−4 (for instance by adding one flagged erasure), the entire complete graph is necessary and sufficient. At width 11 there are eight free sites, split 4+4: five lies require 26 reads, and five lies plus one flagged erasure require all 28.

## Proof

A mixed two-element cut in the complete graph has size 2N−4, which bounds k from above. Every relevant cut has at least two vertices on each side, so the complete graph works up to that bound. Each edge crosses some mixed two-element cut: for a cross-shore edge choose one endpoint and a different vertex on the opposite shore; for a same-shore edge choose one endpoint and any vertex on the other shore. Thus at k=2N−4 not a single edge may be omitted.

For k=2N−5 let H be the graph of omitted pairs, d its degrees. The mixed two-element cut {u,v} loses d(u)+d(v)−2H_uv edges, so
```
d(u)+d(v)−2H_uv ≤ 1  whenever u and v are on opposite shores.
```
Suppose both shores have size at least four. A vertex with omitted degree at least two would need to be joined in H to every vertex of the opposite shore: a cross nonedge in H would violate the inequality. It would then have degree at least four, and each of those neighbors has degree at least one, violating the same inequality even for a cross edge. So H is a matching. If both shores contain endpoints of omitted edges, every pair of such endpoints on opposite shores must itself be an edge of H. A matching then permits only a single cross-shore edge, and no other omitted edges. Otherwise all omitted pairs lie in one shore, and there are at most t/2.

If s=2 and t≥4, the same reasoning rules out degree two on the 2-shore. A vertex of degree at least two on the large shore must be joined in H to both small vertices; it has degree exactly two by the inequality and every other large vertex must have degree zero. Only two omissions are then possible, still at most t/2. If all omitted degrees are at most one, the matching argument applies. For s=t=2 the same degree-two case gives at most two omissions: the opposite vertices then have degree at most one and the remaining vertex must be isolated.

Conversely, deleting a matching on the larger shore costs at most one edge on any mixed pair cut. Every relevant cut of smaller-side size l≥4 loses at most l edges, leaving at least l(N−l−1)≥4(N−5)≥2N−5 (and this case occurs only at N≥8). Thus the mixed-pair upper bound on omissions is attained. Exhaustive checks give exactly four optimal banks at (N,s,t)=(4,2,2) and seven at (6,2,4); for s,t≥4 the proof classifies all optima as complements of perfect matchings on a largest shore.

This is a cut-distance theorem for a fixed observer, not a Gilbreath counterexample or a claim about attainable prime windows.

## Unequal even shores: the whole high-noise band

Put k=2(N−2)−b, so b is the allowed deficit of a mixed two-site cut from the complete graph. If the even sizes satisfy **t≥s+2**, then throughout **0≤b≤t−1** the exact number of omissions is **bt/2**. If t≥s+4, every optimum in this band omits a b-regular graph entirely within the larger shore (it must still pass the cut test). At (s,t)=(4,8), for example, the optima omit 0,4,8,12,16 pairs at b=0,1,2,3,4. The neighboring balanced case is different; see the [balanced top-two thresholds](https://github.com/eliottcassidy2000/math/blob/3ed44e5aaffc1b284dd2486252c746ca3c24cdf7/research/gilbreath-pair-xor-balanced-even-top-two-fault-budgets.md).

For the bound, let u have maximum omitted degree d on the smaller shore S. A mixed cut {u,v} gives d_H(v)≤b−d+2H_uv for each v in the larger shore T. Summing, then bounding the S degree sum by sd, gives
```
2|E(H)| ≤ sd + t(b−d) + 2 deg_H(u,T)
        ≤ tb − (t−s−2)d ≤ tb.
```
In particular if t−s>2, equality requires d=0, and every T degree must be b.

For attainment keep every edge incident to S and put a (t−1−b)-regular graph J on T. Write d′=t−1−b. Choose J with cut capacity at least d′ on odd splits of T: use an empty graph for d′=0, a perfect matching for d′=1, or the connected vertex-transitive cycle power (with antipodal matching for odd d′) and its degree-equals-edge-connectivity theorem for d′≥2.

A relevant cut has a vertices of S and c of T on one side, with 1≤a≤s−1 and 1≤c≤t−1. The kept edges incident to S number a(s−a)+a(t−c)+(s−a)c. This is concave in a for each c and linear in c for each a, so its minimum on the rectangle is at a corner. The corner values are 2s+t−3 and 1+(s−1)t, with difference (s−2)(t−2). Adding the d′ edges in J gives k=2s+t−3+d′. Thus the range reaches all the way down to k=N+s−3.

This is a graph-budget extension, not a claim that the intervening low-noise range for unequal shores is settled.
