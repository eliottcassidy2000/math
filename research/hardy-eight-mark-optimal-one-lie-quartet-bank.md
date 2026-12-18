# Fourteen signed quartets are optimal for one lie on eight names

Continue the [seven-name optimum](https://github.com/eliottcassidy2000/math/blob/6892a7fb7f09657753316cc5fe7e6f8fa685e7c4/research/riemann-witt-seven-mark-one-lie-quartet-optimum.md). The exact fixed, distinct budget rises from twelve on seven names to fourteen on eight. The lower bound holds for actual split depth data at p≥8; the upper works for the full rational linear register. This is a local reconstruction result.

Every named pair must occur in at least three kept quartets: an isolated pair collision changes just the quartets containing it. Fewer than three changes cannot distinguish the two banks after one possibly bad report. Counting pair incidences yields 28·3/6=14. At equality each pair must occur exactly three times, a 2-(8,4,3) design. This condition alone is not sufficient. The affine planes of F₂³ form such a design, but deleting any pair of complementary planes drops the rank from 20 to 18 in the exact modular replay below, while every other two-plane deletion leaves rank 20. The failure also occurs for actual split trees. Fix a nonzero direction d in the common direction plane of the two deleted parallel planes. In the first bank give depth one to the two pairs {x,x+d} in the first plane; in the second bank give depth one to the two corresponding pairs in the other plane, with no other collisions in either bank. These disjoint pair clades are realizable at p≥8. Each remaining plane either does not contain d and detects neither bank, or contains d and contains one such pair in each shore. Those pairs are opposite edges of the same matching, so they cancel in the difference. Exactly the two deleted planes distinguish the banks.

Here is a non-affine design that reaches the lower bound:
```
0123 0124 0156 0257 0346 0357 0467 1267 1347 1356 1457 2367 2345 2456
```
The two signed rows for a quartet subtract one matching sum from each of the other two. Vertex gauges have dimension 8 among the 28 bracket coordinates, so the full rank is 20. After deleting any two of the fourteen symbols, rank over F_101 is still 20 in all 91 cases. A nonzero minor mod 101 certifies the corresponding rational rank, and the gauges bound it above. Thus any two distinct signed registers differ in at least three kept quartets. This is the exact one-error requirement. No relation between the proof-computation prime 101 and the local place is assumed. The lower-bound collision can be realized with distinct residues at any p≥8.

A standard-library replay for the entire upper certificate:
```python
from itertools import combinations
from collections import Counter
E = list(combinations(range(8), 2))
B = [tuple(map(int,s)) for s in "0123 0124 0156 0257 0346 0357 0467 1267 1347 1356 1457 2367 2345 2456".split()]
assert Counter(e for Q in B for e in combinations(Q,2)) == Counter({e:3 for e in E})
P = 101
def packet(Q):
    a,b,c,d = Q
    M = [[(a,b),(c,d)],[(a,c),(b,d)],[(a,d),(b,c)]]
    return [[int(e in M[0])-int(e in T) for e in E] for T in M[1:]]
def rank(Qs):
    A = [r for Q in Qs for r in packet(Q)]
    k = 0
    for j in range(len(E)):
        p = next((i for i in range(k,len(A)) if A[i][j]%P),None)
        if p is None: continue
        A[k],A[p] = A[p],A[k]
        v = pow(A[k][j],-1,P)
        for i in range(k+1,len(A)):
            z = A[i][j]*v%P
            A[i] = [(a-z*b)%P for a,b in zip(A[i],A[k])]
        k += 1
    return k
assert all(rank([Q for i,Q in enumerate(B) if i not in holes])==20
           for holes in combinations(range(14),2))
F = [Q for Q in combinations(range(8),4) if Q[0]^Q[1]^Q[2]^Q[3]==0]
assert Counter(rank([Q for i,Q in enumerate(F) if i not in h])
               for h in combinations(range(14),2)) == {18:7,20:84}
```
The distinction is the same one seen in the nine-read six-name orbit census: incidence measures whether a single hidden change can be seen, but the signed register must also keep the joint directions independent. Here the binary affine tiling has the right incidence and fails under a two-symbol deletion, while a different exact tiling reaches the information bound.

## Integral recovery and the binary comparison

The same 91 survivor matrices split integrally, not just over Q. Set the reference star W_0i and W_12 to zero by using the full invisible subspace (subtract star terms, then the common constant on the remaining edges). This gives twenty integral coordinates for the signed register, over any coefficient ring. In each survivor matrix ordinary elimination with row and column swaps finds twenty successive unit pivots. The check below extends the earlier replay:
```python
def unit_count(Qs):
    J = [j for j,(u,v) in enumerate(E) if u!=0 and (u,v)!=(1,2)]
    A = [[r[j] for j in J] for Q in Qs for r in packet(Q)]
    for k in range(20):
        p = next(((i,j) for i in range(k,len(A)) for j in range(k,20)
                  if abs(A[i][j]) == 1), None)
        if p is None: return k
        i,j = p
        A[k],A[i] = A[i],A[k]
        for r in A: r[k],r[j] = r[j],r[k]
        for i in range(k+1,len(A)):
            v = A[i][k]*A[k][k]
            A[i] = [a-v*b for a,b in zip(A[i],A[k])]
    return 20
assert all(unit_count([Q for i,Q in enumerate(B) if i not in h])==20
           for h in combinations(range(14),2))
```
Thus the bank corrects one wrong signed symbol even for binary entries or modulo 2^m (in the quotient of the full register, not modulo the strict vertex-gauge image). The [separate gauge bit at characteristic two](https://github.com/eliottcassidy2000/abstract-structures/blob/48c431cb289157f0dd1dac8862b2789df8eb3df7/abstract-concepts/split-witt-six-mark-integral-bases-and-gauge-bit.md) is invisible even to the full register; the unit pivots guarantee that this particular puncturing adds no further integral loss.
