# Second Moore pentagon XOR shell: move one star leg to a pendant
Rotation 92/223, 000066 tree d35199df704b571ad0ccebdc6b19992cbaaa182c. The source's abstract partitioning theme leads to partitioning incident/nonincident edge pairs in the preceding pure graph problem.

Let t be minimum edge count modulo cuts and w the number of odd pentagons, as in [the exact first-shell theorem](https://github.com/eliottcassidy2000/math/commit/8d625d3ca0da4d71498db17c2e90fcf16cc1e1ea). For d=7 or conditionally57 and 3≤t≤floor(d/2), the second-smallest distinct weight at fixed t is
 **V_t=t(d−1)(d−t)+2d(t−2)**,
 attained precisely by a (t−1)-edge star with an additional edge at one leaf, not incident to the center. For t=2, the second weight is V₂=2(d−1)²−2, attained by two disjoint edges separated by one edge of a 3-edge path. Distinct such sets give distinct cut cosets.

## Proof
Write a for adjacent pair count. For any nonstar t-set, its maximum degree q≤t−1. If q≥2, the center split bounds a≤f(q)=binom(q,2)+binom(t−q,2)+(t−q), a convex function in q. On [2,t−1] endpoints agree at A=binom(t−1,2)+1. For q strictly interior the inequality is strict. At q=2 with t≥5, use a≤t from degree bound, which is strictly less than A. At t=4, degree2 equality a=4 requires all active degrees2, a 4-cycle, impossible. At t=3, q=2=t−1. Disjoint matching q=1 has a=0. Thus a=A only when a (t−1)-edge star has a single remaining edge meeting one leaf, and triangle-freeness prevents meeting two leaves. This is the stated pendant carrier.

The pendant carrier has t−2 nonadjacent pairs: its additional edge and the other t−2 star legs. All cooccur once in a pentagon, and each of those pentagons must use the star leg to the pendant leaf, since that leg is the unique cross-edge of the specified pair. The pentagons are distinct (a pentagon uses only two edges incident to the star center), contain exactly three selected edges, and no other triple occurs. Thus first- and second-order inclusion counts give w=t(d−1)²−2[(d−1)A+(t−2)]+4(t−2)=W_t+2d(t−2).
If a≤A−1, the pair-only lower bound gives w≥t(d−1)²−2[(d−2)(A−1)+binom(t,2)], strictly above V_t by at least 2(d−2)−4(t−2)>0 because t≤floor(d/2). Hence the exact unique second type.
At t=2 use the pair count directly: adjacent overlaps d−1, disjoint overlap either1 or0. The overlap-one case is attained by the outer edges of a simple length-three path and has the stated second weight.

The equality counts at t≥4 are N binom(d,t−1) (t−1)(d−1), N=d²+1 (choose center, legs, selected leaf, external neighbor). For t=3 divide by two since a 3-edge path has two degree-two possible centers. At t=2 count |E|(d−1)² by choosing the unique middle edge and one outer edge at either endpoint. Injectivity modulo cuts follows from edge connectivity d and t≤floor(d/2), as previously proved.

## Conditional degree57: second weights even allowing all higher cosets
For threshold t≥j, the minimum is W_j. For j1 the next distinct value is W₂=6160. For j2…14 it is V_j, for j15…27 it is W_(j+1) because W_(j+1)−W_j=56(56−2j) and V_j−W_j=114(j−2) (j≥3), crossing between14 and15. At j28 the second weight is V₂₈=48436, still sharp over every larger t: the [earlier pair-plus-root bound](https://github.com/eliottcassidy2000/math/commit/8d625d3ca0da4d71498db17c2e90fcf16cc1e1ea) at t29…74 has minimum48442 (only six larger!), and t≥75 has average bound≥48750. This is an exact distinction between the second minimum of a fixed shell and the next shell itself. The second minimum at the outermost local shell is separated from all larger cosets by an exact *proved lower fence* of six, not a claim that weight48442 occurs.

```python
from math import comb
d=57; N=d*d+1; K=d//2
def W(t): return t*(d-1)*(d-t)
def V(t): return 2*(d-1)**2-2 if t==2 else W(t)+2*d*(t-2)
B=[]
for t in range(29,75):
    a=max(min(t*(q-1),comb(q,2)+comb(t-q,2)+t-q)
          for q in range(1,29))
    B.append(max((N*t+4)//5,t*(d-1)**2-2*((d-2)*a+comb(t,2))))
assert min(B)==48442>V(28)==48436
print([(j,W(j),W(2) if j==1 else min(V(j),W(j+1)))
       for j in range(1,28)]+[(28,W(28),V(28))])
```

## Archive links
* [Moore edge-grid transversal glue](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore-edge-grid-transversal-and-smith-gluing.md): actual edge-neighbor pairs determine integral contrast, not just margins.
* [Rounded mover pentagon screen](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore57-rounded-mover-projection-and-pentagon-screen.md): partitioning into named physical groups strengthens a summed charge.
* [Petersen critical deletion tetrahedron code](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-critical-deletion-tetrahedron-code.md): equality shapes may fail when named triple compatibility is discarded. The four-extra-parity correction per triple is essential here.
* Peer [positive versus negative Moore eigenvector equality shapes](https://github.com/eliottcassidy2000/abstract-structures/blob/bca35c374ac0c6ac4df5a543de8c5460bc74b4f7/frontier/moore-eigenvector-dual-minimum-norm-recursion.md): equality requires actual geometric structure rather than aggregate norm. Our next extremal carrier is a named pendant, not an eigenvector or a projective plane.

No Moore existence assertion.
