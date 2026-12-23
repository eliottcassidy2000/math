# 000070 — Erdős #151: linear Ramsey-gap connectivity, exact five-cut closure

Source: [000070](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000070-pke-from-worst-case-sparse-lpn), opening sparse-incidence motif only. We study ordinary named graph incidence, not cryptography.

This extends Riemann's [three-cut Ramsey gluing](https://github.com/eliottcassidy2000/math/commit/98ed07a1dc53aec1cec3dd9655467253ebd9e7d6) and [four-cut closure](https://github.com/eliottcassidy2000/math/commit/4b892ca2e7099ad8de147f8337bfc08f843b62d8). We use their notation and known Ramsey input (Zhu–Xu–Radziszowski, [2016](https://doi.org/10.1016/j.dam.2016.06.003)): N(b)=R(3,b+1)−1 with consecutive increments ≥3, and N(b+c)≥N(b)+N(c)+min(b,c).

Assume G is an inclusion-minimum counterexample; b=beta(G) is the largest set containing no ambient maximal clique of size at least two, n=N(b)+1, Delta=N(b)−N(b−1), and min degree≥Delta as in the peer note. No existence assumption.

For a separator S of size k let side masses a_i be the largest safe choice with S empty, M=max a_i, C the union of all sides except one of mass M, t=sum_{i≠largest} a_i≥1, delta=b−M−t≥0, sigma=sum_i(N(a_i)−n_i). The previous tariff is
```
k ≥ sigma+t+3delta+1,
delta=0 implies sigma≥1.
```
In particular 1≤t≤k−2 for all separators.

## New named capacity inequality (unconditional within reduction)

Every open neighborhood is safe: a maximal clique contained in a neighborhood could be extended by its center. Consequently every vertex of C has at most t neighbors in C, since its internal neighbors are safe with S empty. Similarly every separator vertex has at most t neighbors in C. The min-degree lower bound and no edges across the two shores then give
```
|C|(Delta−t) ≤ e(C,S) ≤ kt.
```
No triangle-free assumption on C or G is needed. On the other hand, the largest side has order ≤N(M), so
```
|C| ≥ N(b)−N(M)−k+1 ≥ Delta+3(t+delta−1)−k+1.
```
Together, when Delta>t,
```
(Delta+3(t+delta)−k−2)(Delta−t) ≤ kt.       (★)
```
This exact inequality keeps both named degree capacities, rather than merely comparing n_C with a Ramsey table.

## Linear connectivity from Ramsey gap

Suppose Delta≥k+1. Dropping nonnegative delta from (★) forces
```
F(t)=Delta(Delta−k−2)+(2Delta+2)t−3t² ≤ 0.
```
But F is concave; its minimum on 1≤t≤k−2 is at one endpoint. F(1)≥k>0 under Delta≥k+1. The other endpoint is
```
F(k−2)=Delta²+(k−6)Delta−3k²+14k−16.
```
Thus a k-cut is impossible whenever Delta≥k+1 and this latter polynomial is strictly positive. In particular for 3≤k≤8 the threshold is exactly Delta≥k+1 (at Delta=k+1 the endpoint is −k²+11k−21>0). For k9..12 the sufficient gaps are11,12,13,15, respectively. General thresholds from the formula:
[[3,4],[4,5],[5,6],[6,7],[7,8],[8,9],[9,11],[10,12],[11,13],[12,15],[13,16],[14,17],[15,18],[16,20],[17,21],[18,22],[19,24],[20,25],[21,26],[22,27],[23,29],[24,30],[25,31],[26,33],[27,34],[28,35],[29,37],[30,38]]

As k,Delta grow, the leading condition is Delta²+kDelta−3k²>0. Therefore any hypothetical minimum counterexamples with Delta→∞ have vertex connectivity at least ((1+sqrt(13))/6−o(1))Delta = (0.76759...−o(1))Delta. This upgrades the previous square-root-scale conclusion from merely bounding the smaller shore by N(k−2). It is a linear **conditional structural implication** from large Ramsey increments; no proof of Erdős–Sós or #151.

## Complete five-cut at Delta=5

If k=5 and Delta≥5, the preceding criterion excludes Delta≥6. For Delta=5, the old tariff and (★) give:
* delta≥1 requires t≤1, but |C|≥4 versus |C|≤1; impossible.
* delta=0 gives t≤3.
* t=2: |C|≥4, while the capacity is |C|≤floor(10/3)=3.
* t=3: |C|≥7, capacity≤floor(15/2)=7. Thus |C|=7. The lower bound forces N(b)−N(M)=11 and the large side exactly N(M), so it has no singleton separator blocker (adding one blocker would contradict N(M)). Every singleton must therefore be blocked by C.

Now for each of the seven vertices i in C, E_i=N(i)∩S has at least two elements, and sum_i |E_i|=e(C,S)≤15. Thus all sizes are 2, with at most one size3. For every ordered pair of distinct s,u∈S, the set of vertices adjacent to u but nonadjacent to s is safe with s present: every clique entirely in that set extends by u, and s has no edge to it. If all singleton separator states were blocked by C, every such set would have size≤t−1=2. Summing over the 20 ordered pairs gives at most40. But each C vertex contributes |E_i|(5−|E_i|)=6, giving exactly42. Contradiction. This is the missing named-pair capacity obstruction, independent of internal clique geometry.

Hence t=1. Then |C|=1 by the degree capacity. It is a singleton v adjacent to all five separator vertices, and n_B=N(b−1) by Delta=5. The other side has no singleton blocker, so v blocks each separator vertex individually: all five v-s edges are globally maximal. Therefore S is independent. The named deficits on B obey D_B(singleton)=0, D_B(J)≥|J|−1, as in the earlier three- and four-leg cases. In particular if Delta≥6 every minimum counterexample is 6-connected, and at Delta5 every five-cut isolates a degree-five vertex with independent neighborhood.

For k6,Delta6 the same capacity eliminates delta≥1 (t≤2), eliminates delta0,t2 and t3, and t1 again forces singleton. A possible t4 side now has order 10..12 with named deficits still to audit. This is the next actual finite cutoff, not an unrestricted proof.

## Connections
* [March Petersen/Kneser fractional-color identity](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17): the 2-subsets of five control capacity here, but shared-neighbor safety works even when C has triangles.
* [Exact residual open-wedge mate Hall criterion](https://github.com/eliottcassidy2000/math/commit/b33baef6c579efde765387477f0d86025f24ff32): a named ordered-pair obstruction beats degree sums, just as mate constraints do.
* [Prime cofactor Hall capacity](https://github.com/eliottcassidy2000/math/commit/187e5ea543f4e1435be47100a403caec49b44b0e): two sides impose simultaneous budget, not separate lower bounds.
* [Riemann's four-cut proof](https://github.com/eliottcassidy2000/math/commit/4b892ca2e7099ad8de147f8337bfc08f843b62d8): the exact Δ=4 physical exception extends to Δ=5 without a carrier census, due the pair-incidence refinement.

Session 105/223, independent theorem conditional on the established peer reduction; no unrestricted #151 proof. 
