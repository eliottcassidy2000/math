# The balanced even XOR bank gains one extra omission at the boundary

Let the two mask shores each have even size s≥2. A relevant cut meets both shores oddly. At cut threshold k=3s−3, the optimum number of omitted reads from the complete bank is
```
s(s−1)/2 + 1.
```
In particular the full one-shore omission construction misses by exactly one at b=s−1 in the deficit notation k=4s−4−b. This is the first rung beyond the balanced interval in the [high-noise formula](https://github.com/eliottcassidy2000/math/blob/102cce1ca23517c739cfdec789a22d90f6f123ae/research/gilbreath-pair-xor-even-high-noise-sharp-omission-interval.md). At width 11, s=4, this means 21 reads for four lies, rather than 22 from the one-shore pattern.

## Upper bound

Let H be the omission graph, with maximum degrees α,β on opposite shores. For every mixed pair u,v,
```
d(u)+d(v)−2H_uv ≤ s−1.
```
If α+β≤s−1, summing the maxima is enough to bound 2|E(H)| by s(s−1). If α+β=s, all max-degree vertices on opposite shores must be adjacent in H, so there are at most β on the first shore and α on the second. Counting one extra unit above the reduced maximum on each shore gives degree sum at most s(s−2)+α+β=s(s−1). The last case is α+β=s+1. Here every first-shore vertex of degree at least α−1 must be adjacent to any chosen vertex of degree β; thus at most β vertices can exceed α−2. Symmetrically at most α can exceed β−2. The degree sum is at most s(s−3)+2(α+β)=s(s−1)+2.

## Attainment

Omit K_(s−1,2) across the shores and a clique on the remaining s−2 vertices of the second shore. This gives exactly the claimed count. The omitted degrees on the first shore are 2 and 0; on the second, the two helpers have degree s−1 and the rest have degree s−3. Mixed pairs lose at most s−1 reads: the high cross pair is joined by an omitted edge, which earns the subtraction of two.

For s≥6 and a larger relevant cut, use its smaller shore size l≤s. At most two vertices have omitted degree above s−3, each by two. The retained cut size is at least l(s+3−l)−4. For 4≤l≤s−2 the minimum at either endpoint is at least 3s−3. For l=s, at least one cut vertex belongs to the first mask shore and has degree ≤2, saving another s−5≥1. For s=4 the only remaining cut size is four, with shore occupancies 1+3 up to complement. If it uses both cross helpers it loses at most six cross edges and one internal edge; if it uses just one helper it loses three cross edges and no internal edge. Thus at least nine reads survive. For s=2 only mixed pairs need checking.

The same construction was checked against every relevant cut for s=4,6,8,10. It complements the [unequal-shore result](https://github.com/eliottcassidy2000/math/blob/aa84351a33acbe04c9aefab1c3865644eac25a39/research/riemann-gilbreath-pair-xor-even-order-maximal-lies.md) and makes no claim about the remaining intermediate thresholds or the primality of a template.
