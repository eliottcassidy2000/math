# Optimal repeatable Gilbreath reserve banks can also balance their physical leaf load

The [known repeatable comparison optimum](gilbreath-tight-reserve-many-cells-repeated-lie-certificates.md) protects a known k-minority lane against every lane with fewer minority cells. Its general construction uses a repeated path, where the two ends can carry many private majority leaves. The [clique-sharing construction](https://github.com/eliottcassidy2000/abstract-structures/blob/b9eadc2a5ffc0550ad387087e7ee80881adb9717/abstract-concepts/gilbreath-tail-reserve-clique-sharing-exact-fault-cost.md) balances the leaves at special distances. Here is a simultaneous optimum for both total read count and the maximum number of private leaves on any minority site.

Let d=2t+e+1, so t wrong reports and e marked erasures require cut distance d. For k≥3 and d≥k−1, except (k,d)=(3,2), the same optimal repeated-query count
```
E = kd − floor((k−1)(d−1)/2)
```
is attained with minority leaf counts differing by **at most one**. Their maximum is exactly ceil((d+k−1)/k), which is best among all valid private-leaf banks even without prescribing the overall count. Sufficient majority supply is B=kd−2 floor((k−1)(d−1)/2). For k=2 the analogous balance follows by putting all shared comparisons on the only internal pair; for k=1 there is no balancing choice.

## Design and verification

Write r=d−1 and W=floor(r(k−1)/2). As in the known private-leaf scheme, find an internal multigraph H with W edges, internal degree ≤d, and
```
2 e_H(S) ≤ r(|S|−1)   for every nonempty S.
```
Attach d−deg_H(i) distinct private opposite-sign leaves to minority site i. Flipping a set S of minority sites and ≤|S|−1 majority sites gives at least d|S|−2e_H(S)−(|S|−1)≥d changed reports. Conversely global complement lets every bad row be written with just this budget of majority flips.

Use a cycle on the k sites and place q=floor(r/2) identical copies on each edge. Any proper subset of the cycle induces a forest, so the inequality holds inside it. When kq≥W remove T=kq−W copies: first remove floor(T/k) whole layers, then remove one copy on each of the remaining T mod k edges. For a remainder at most floor(k/2), use a matching of that size; otherwise remove on the complement of a matching of size k−(T mod k). In both cases the number of removed copies incident to a vertex differs from that at any other vertex by at most one. No edge is overdrawn. The total remaining W makes the full-set inequality hold, and the private leaves likewise differ by at most one.

The only case in the asserted range with kq<W is odd k≥5 and d=k−1. Then W=kq+1: keep the q layers and add one chord. A proper subset containing the chord with |S|≥3 has slack of at least two in the doubled inequality, and a two-site chord has multiplicity one ≤q. Its degrees again differ by one.

For the lower bound on the largest leaf load, flip all k minority sites and also any k−1 of their private leaves. There must be at least d+k−1 leaves in total (fewer than k−1 would allow flipping all attached leaves, with distance zero). Hence one site needs at least ceil((d+k−1)/k) leaves. The constructed B is d+k−1 or d+k. The latter happens only if k and d are even, in which case d+k−1 is odd and increasing it by one does not increase the ceiling after division by even k. The construction reaches the claimed maximum.

At k=8,d=14 this uses 67 reads: 45 internal and 22 leaf reads, with 3 leaves on six sites and 2 on the other two. The same minimum total therefore need not concentrate leaf reads at the ends of a path. This is a claim about independently faulty repeated reports; if a physical sensor is wrong in every copy, it uses a different error model.

## Minimum number of distinct internal pairs

The construction is also sparse in physical pair addresses. In the degree-tight private-leaf scheme (every minority has total query degree d), every bank at the optimal total has W internal reports.

For the support lower bound one can avoid that equivalence entirely. In such a degree-tight bank, every connected component of the internal graph has at least one private leaf (else flipping the component is invisible). It in fact has at least d+s−1 leaves for a component on s sites, by flipping the entire component and up to s−1 of its private leaves. Thus its internal weight is at most floor(r(s−1)/2). If there were two or more components, the total would be strictly less than W for r≥2. The internal support is connected.

Restrict the support comparison to banks in which every minority site has at least one private leaf, as in the constructions here. Every edge multiplicity is then at most floor(r/2): flip its endpoints and one of their leaves to obtain the two-site cut bound.

In this subclass, a connected tree of k−1 distinct internal pairs can hold at most (k−1)floor(r/2) copies. For even d this is strictly below W, so at least k named internal pairs are necessary. The cycle attains exactly k, except odd k with d=k−1, when W=k floor(r/2)+1 and k+1 pairs are necessary and sufficient. For odd d≥5 a tree at W would require every pair weight r/2≥2. Its private-leaf counts then differ by at least two because tree degrees are not all equal. So exact degree balance also requires k pairs there, attained by the cycle. These statements concern distinct *internal* pairs, separate from the total report optimum. The [companion degree-balanced construction](gilbreath-copied-known-reserve-all-high-distances.md) minimizes the total too; the cycle here gives an explicit sharp bound on how many named internal pairs need to carry those copies.

## Exceptional two-distance corner

At k=3,d=2 the optimum is 6, not 5, even if majority comparisons are unrestricted. With five total reads, the singleton and all-minority cuts force exactly one internal minority edge ab, four boundary edges and no majority–majority edges: the singleton degrees require at least six incidences, and flipping all minorities plus up to two majority endpoints makes the outside budget at least four. The remaining boundary pattern has one edge from each of a,b and two from c. If the boundary uses at most two majority endpoints, flipping all three minorities and all those endpoints gives distance zero. Otherwise, if the a and b edges share a majority endpoint then both c edges must use other endpoints, and flipping a,b and the shared endpoint gives distance zero. If the a and b edges use distinct endpoints, at least one of the two is not adjacent to c (there are at least three endpoints in total). Flipping a,b and that endpoint gives distance one. Six repeated matching reads (two per minority site) attain two with at least three available majority sites.

The [Petersen nonlinear checks](https://github.com/eliottcassidy2000/abstract-structures/blob/f591222a41bcf8cc60cc7549b02feba2f51762d0/concepts/exact-vs-noisy-traces/projective-plane-petersen-flag-xor-vs-nonlinear-repair.md) and [fair-XOR collapse](https://github.com/eliottcassidy2000/abstract-structures/blob/fae8d774d47711fc624bba3d99105e9ea89f3910/concepts/exact-vs-noisy-traces/petersen-fair-xor-checks-repeat-singletons.md) illustrate other notions of balance; this result balances physical leaf load, not outcomes across a table. The known reserve is supplied as input. Nothing here guarantees that actual prime gaps supply it or pays an integer driver budget.
