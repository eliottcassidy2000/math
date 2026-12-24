# Four-site homogeneous tests plus DT suspensions settle Paley path H2 from 27 onward

2026-12-24. Combine the [five-site cone comparison](https://github.com/eliottcassidy2000/math/commit/740910138f692bab834740fcaf8371b170abd6b8) with the [exact DT suspension identity](https://github.com/eliottcassidy2000/each-problem/commit/85618d246b228167095af9d2d8f8d5c710852fca).

**Theorem 1.** For any tournament where every subset of at most four sites has a homogeneous exterior vertex, integral path H2 vanishes already using individually legal DT 3paths as fillings (both conventions). In particular every Paley tournament of field order N≥27, N≡3 mod4, has integral path H2=0. We do NOT claim simplicial H2 vanishes under the four-site hypothesis alone.

For cyclic triangle T, two homogeneous cone choices p,q always have the same boundary. If compatible (their common triangle edges together with the two cone points form transitive four-sets), their difference is filled by the ordinary directed tetrahedron prism on [p,q]*∂T. Incompatibility is exactly p→T→q→p, up to interchange. The difference is then the literal cyclic mediator suspension, an integral DT boundary by transfer404: sum the three directed paths (p,u,v,q) over the cyclic edges u→v of T. Every path has the two internal skips p→v,u→q, so is individually legal in Ω3; the forbidden endpoint terms cancel around the three-cycle. Its boundary is the sum of the three triangles (u,v,q)−(p,u,v), precisely the signed difference of the two cones (up to the common cone sign). No fifth homogeneous witness is necessary.

For each full-simplex tetrahedron σ choose a homogeneous q to its four sites. Replace any fixed cyclic-face cone by q's cone using the previous local path 3-chain. The resulting boundary image is filled by the simplicial cone over the transitive faces (already-coned terms have repeated q and vanish). Apply the full-simplex filling argument exactly as in the five-site proof, now into Ω rather than X, and the mediator replacement surjection of Z2(X) modulo DT. Thus every path cycle is a DT boundary. All signs and equations are integral.

For Paley order N, the four-site even-character bound is (N−15−2√N)/8: there are six degree-2 and one degree-4 terms, root error at most two times eight before division. It is positive for N>25. All field orders N≡3 mod4 with N≥26 start at 27. This covers every large Paley (not an arbitrary DRT).

**Theorem 2.** For Paley tournaments, simplicial H2 vanishes for all N≥60, and also N=31,43,47,59 by exact finite connection tests. In fact N≥31 suffices among admissible Paley field orders.

For a cyclic triangle, let A,B be its homogeneous source and sink sets. Its compatible cone graph is the two cliques A,B connected iff at least one arc A→B exists (if a shore is empty but the other nonempty, it is connected already). The root terms in the triple character expansion vanish because each anchor is mixed to the other two; pair sums are −1 and the cubic character sum has absolute value at most 2√N. Hence a+b=(N−3)/4, ab≥(N²−10N+9)/64.

The skew Paley matrix S has S^T S=N I−J and S1=0 (quadratic difference character orthogonality). If all cross arcs go B→A, then ab=|1_A^T S 1_B| ≤ √N sqrt(a−a²/N) sqrt(b−b²/N). So ab(1−1/N)≤3(N+1)/4. This contradicts the lower product bound for N≥60: the difference after clearing denominators is N³−59N²−29N−9>0 at 60 and increasing thereafter. Therefore each compatible cone graph is connected. Along its edges ordinary tetrahedron prisms compare any pair of cones in X; the four-site homogeneous tetrahedron proof works in X itself. This uses spectral mixing only for the cone-point connectivity, not as a surrogate for the actual boundary identity.

## Exact small tests

For each p in [7,11,19,23,31,43,47,59], enumerate all cyclic triples and four-sets in the prime field, check actual compatible cone-point connectivity and actual homogeneous exterior vertex. The counts (p, cyclic triples, disconnected-or-empty cone graphs, four-sets without homogeneous witness) were
(7,14,0,35), (11,55,55,220), (19,285,114,456), (23,506,0,253), (31,1240,0,0), (43,3311,0,0), (47,4324,0,0), (59,8555,0,0).
Over F27=F3[x]/(x³−x−1), counts are (27,819,117,0): the four-site path criterion holds while the compatible simplicial cone graph does not always connect. This is an explicit distinction, not a claim of simplicial nonvanishing at 27. Between 31 and 60 all admissible field orders are the four primes tested, so the stated simplicial threshold is exhaustive.

```python
from itertools import combinations
for p in [7,11,19,23,31,43,47,59]:
    R={i*i%p for i in range(1,p)}
    A=lambda u,v:(v-u)%p in R
    tri=badcone=bad4=0
    for T in combinations(range(p),3):
        a,b,c=T
        if A(a,b)==A(b,c)==A(c,a):
            tri+=1
            P=[u for u in range(p) if u not in T and all(A(u,v) for v in T)]
            Q=[u for u in range(p) if u not in T and all(A(v,u) for v in T)]
            badcone+=not(P or Q) or (bool(P and Q) and not any(A(u,v) for u in P for v in Q))
    for W in combinations(range(p),4):
        bad4+=not any(all(A(u,v)==A(u,W[0]) for v in W) for u in range(p) if u not in W)
    print(p,tri,badcone,bad4)
```

Archive lenses: [March DT plus cancellation](https://github.com/eliottcassidy2000/math/blob/ba00f856c98f8eedfef3d76ccc26ae0f1d0ed317/01-canon/theorems/THM-101-dt-cancel-filling.md), [Paley Hasse topology](https://github.com/eliottcassidy2000/math/blob/06baf344cbc2de14e9af24fc895bc69c86621211/research/littlewood-paley-first-topological-defect-hasse.md), and [March forbidden degree-three bank](https://github.com/eliottcassidy2000/math/blob/ba00f856c98f8eedfef3d76ccc26ae0f1d0ed317/01-canon/theorems/THM-151-omega3-formula.md). The extra ordered paths precisely repair the incompatible geometric cone; the two chain models are not interchangeable at every site. The small Paley orders below27 and arbitrary tournaments remain outside these sufficient tests.
