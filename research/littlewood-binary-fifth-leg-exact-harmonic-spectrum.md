# Exact harmonic spectrum of the binary fifth-leg matching clock

Follow [the 8 by 6 chart computation](littlewood-binary-fifth-leg-s3-matching-clock.md). Let X be its cross-chart adjacency and Y the within-chart adjacency, eight disjoint K6. The matchings commute with within-chart J6, so X and Y commute. The full fifth-leg graph is A=X+Y.

The regular S3 holonomy has a sign quotient: selecting one root chart and transporting its even/odd labels, then reversing sign on the other seven charts, produces a bipartition of X. The chart lists in the previous proof have the following respective labels:
```
010101
100011
010101
100011
111000
001110
001110
111000
```
Every same-color pair from different charts has exactly two common neighbors; same-chart distinct vertices have none. Every vertex has seven neighbors. These 2304 ordered pair counts were replayed exactly from the enumerated adjacency. Equivalently order the two shores by charts then within-chart labels. For the 24 by 24 bipartite incidence block H of X,

    HH^t = H^tH = 7 I_24 + 2 (J_24 − I_8 ⊗ J_3).

Thus H is a group-divisible incidence structure with three sites per group, not a random matching cover. Its squared singular spectrum is 49 (mult.1), 1 (mult.7), 7 (mult.16). Hence X has eigenvalues +7,−7 (each once), +1,−1 (each seven times), +√7,−√7 (each sixteen times). The chart-constant subspace carries K8 adjacency: 7 once and −1 seven times, with Y=5. On its orthogonal complement Y=−1. Therefore the exact full spectrum is

    12 (1), 4 (7), −8 (1), 0 (7), −1+√7 (16), −1−√7 (16).

All multiplicities add to 48. The graph is 12-regular, its triangle count is 8 binom(6,3)=160, and trace(A³)=960, independently confirming the fifth-leg clique count. In contrast the cross-chart graph is bipartite and triangle-free, with group-divisible common-neighbor law.

This gives a recursive-symmetry dictionary: the complete K8 chart clock captures only 8 dimensions; the sign shore contributes another 8; the 32-dimensional remainder is an exact hidden two-mode harmonic plane. Its absolute eigenvalue √7 for the cross-clock is larger than the named quotient nonconstant rate 1, just as the earlier nine-clock named-partner mode escaped the clean/mixed quotient. It is an explicit finite graph analogue, not a universal tournament count or arithmetic theorem.

Replay after constructing C,P as in the predecessor:
```python
from collections import deque
V=[(i,a) for i,c in enumerate(C) for a in c]
X={(i,a):{(j,P[i,j,a]) for j in range(8) if i!=j} for i,a in V}
color={V[0]:0}; Q=deque([V[0]])
while Q:
    v=Q.popleft()
    for w in X[v]:
        if w not in color:
            color[w]=1-color[v];Q.append(w)
        else:assert color[w]!=color[v]
assert len(color)==48
for v in V:
    for w in V:
        expected=7 if v==w else 2 if v[0]!=w[0] and color[v]==color[w] else 0
        assert len(X[v]&X[w])==expected
```
