# Exact robust budgets for grouped carry probes

There are c active factor components, with one orientation sign per component and a shared global reversal. Use nonadaptive grouped scalar probes that read all relative signs within their chosen group, constructed by the positive marked weights of the grouped decoder. Take 3<=r<=c as the maximum group size, and allow repeated group readings as separate reports. To survive s erasures and t adversarial corruptions, put d=s+2t+1. For d>=2 the exact minimum report budget is
\[
m=\left\lceil\frac{c\,d}{r}\right\rceil.
\]
At d=1 it is the separate noiseless budget ceil((c-1)/(r-1)). The grouped scalar construction is broader than one raw coefficient: a single report may combine up to 2^r raw reads.

## Why the code distance is a hypergraph cut

Two orientations differ in their sign assignments across a nontrivial subset A of components, modulo reversal. A report is different exactly if its group meets both A and its complement. Thus the distance is the minimum number of crossing hyperedges over nontrivial cuts. Unique correction for s erasures and t arbitrary errors is equivalent to distance >=s+2t+1, as follows by splitting any remaining differences in a closest pair between the two possible error patterns. Singleton cuts force at least d incidences per component, and each report gives at most r incidences. This proves the lower bound, even for group probes that fail to use all information in a group.

## An optimal circular construction

Arrange the c components on a circle. At each starting position i=0,...,c-1 put
\[
b_i=\lfloor(i+1)m/c\rfloor-\lfloor im/c\rfloor
\]
copies of the group of r consecutive vertices starting there. Periodically extend the b_i. Every interval of l starting positions contains at least floor(l m/c) reports, by telescoping. In particular every vertex belongs to at least d reports.

Consider any nontrivial cut and write its two colors in runs around the circle. If a run has length less than r, choose a vertex in that run: every group through it crosses the cut, giving at least d. Otherwise all runs have length >=r. Each color boundary is crossed by precisely the groups starting in an interval of r-1 adjacent starting positions. Choose two distinct boundaries. Their start intervals are disjoint since adjacent boundaries are separated by at least r. Together they have at least
\[
2\lfloor(r-1)m/c\rfloor \ge 2(d-\lceil d/r\rceil)\ge d
\]
reports, using r>=3 and d>=2. Thus every cut has the required distance. The lower bound and construction agree. When d<=r and r<c the starts are distinct, so the construction does not require repeated groups.

At c=5 and one erasure, pair reports need the five pentagon edges, whereas three-component grouped reports require only ceil(10/3)=4. For one corrupt report and r=3, c reports suffice and are necessary. The proof does not charge the weights as separate raw measurements; if the underlying reader only exposes one raw coefficient at a time, that is a different cost model.
