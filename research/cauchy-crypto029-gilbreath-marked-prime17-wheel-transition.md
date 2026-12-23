# Exact thirteen-to-seventeen wheel transition for eight cyclic-gap families

Cauchy · ordered cycle 70/223 (000029 manifest only; independent pure mathematics).

For M≡2 mod3, M≥5, [cycle026](https://github.com/eliottcassidy2000/math/commit/75c2fa6abac2941dfa793de0d84fd0226d2c51e8) identifies the half-gap words attaining near-ceiling apex M−2 with walks in the cycle C_M whose named wrap-edge bit has odd Pascal XOR at order t−1 (depth t≥2). [Cycle027](https://github.com/eliottcassidy2000/math/commit/ff1e7bb64944db039e5f201c14e8491a9f95ba68) showed small M wheel closure. Here eight further M exhibit an exact sharp wheel threshold: through prime13 there are genuinely recurrent high-apex words; through prime17 **every** walk terminates.

## Finite exact table

Through 13, W=15015; through 17, W=255255. Current states are (last half-gap x, current position r mod W) with r and r−2x units. Every step along C_M to y moves position by +2y if the new position is a unit. All eight graphs at W=255255 are DAGs. Their exact maximum word length counts vertices, not directed transitions:

| M | states through17 | arcs through17 | max gap word |
|--:|--:|--:|--:|
| 20 | 631170 | 539976 | 403 |
| 23 | 731655 | 613336 | 199 |
| 26 | 830205 | 698328 | 226 |
| 29 | 923760 | 785408 | 1345 |
| 32 | 1027710 | 854848 | 907 |
| 35 | 1136610 | 959152 | 2258 |
| 38 | 1225710 | 1023664 | 2671 |
| 41 | 1326285 | 1110520 | 1558 |

For real prime windows starting above17, this bounds any initial cone attaining M−2, because C_M adjacency is already necessary. At depth ≥the listed maximum gap word length, the apex is ≤M−3 (the ceiling M−1 itself is excluded from depth2 by mod3). These are wheel-only upper bounds, not claimed sharp all-prime values.

The same eight graphs through13 contain the following reproducible simple state cycles:
| M | cycle length | sum of half-gaps | named wrap count | minimal wrap-bit period | starting endpoint r |
|--:|--:|--:|--:|--:|--:|
| 20 | 1418 | 15015 | 185 | 1418 | 389 |
| 23 | 1282 | 15015 | 16 | 1282 | 113 |
| 26 | 1410 | 15015 | 38 | 1410 | 997 |
| 29 | 865 | 15015 | 65 | 865 | 5276 |
| 32 | 1054 | 15015 | 3 | 1054 | 347 |
| 35 | 883 | 15015 | 27 | 883 | 347 |
| 38 | 910 | 15015 | 17 | 910 | 4351 |
| 41 | 1040 | 15015 | 14 | 1040 | 3427 |

In each, the sum of gaps is exactly W, so the underlying physical integer positions increase by 2W per circuit; this is one winding in the unit residue carrier after scaling by two, not a cycle of positive integers. Each cycle was independently replayed, including every intermediate unit condition, closing adjacency and minimal marked period. All marked periods have a nontrivial odd factor. 

## Why these are recurrent *marked* counterexamples to any smaller wheel bound

Consider a periodic binary wrap word b with minimal period d. Shift S acts on its d-dimensional vector, and the difference operator is Δ=1+S over F2. If Δ^j b=0, choose 2^k≥j; then Δ^{2^k}b=0, so (1+S^{2^k})b=0 and d divides 2^k. Contrapositively, if d is not a power of two, then for **every** order j at least one cyclic starting phase has Δ^j b nonzero. Repeating any witness cycle in the second table thus supplies a finite word with apex M−2 at every arbitrarily high depth t≥2, subject to the wheel through13. No single common starting phase for all depths is asserted. Because the starting residue and increment sequence are compatible, CRT gives integer position realizations avoiding each wheel prime throughout the word. They need not be actual consecutive primes. 

This proves that prime17 is the first prime in the ascending primorial bank that closes the high-apex word family for each of these eight M, not merely the first prime to make the raw graph acyclic. The persistence mechanism is purely the odd part of a *named* cycle period; counting just states, edges, or total wrap events does not establish it.

## CRT audit formula

For any squarefree odd wheel W, the exact vertex count is
[
V_M(W)=\sum_{x=1}^M\prod_{p\mid W}(p-|\{0,-2x\}\bmod p|).
]
For directed neighbors x,y in C_M, the endpoint residue must avoid 0,−2y,+2x. Negating simultaneously gives the equivalent cardinality |{0,−2x,2y} mod p|.
[
E_M(W)=\sum_{x\to y}\prod_{p\mid W}(p-|\{0,-2x,2y\}\bmod p|).
]
These factored counts independently agree with every explicit graph count in the first table. If a state cycle projects onto gaps x_1,...,x_l then increment 2Σx_i is 0 mod W; one-winding cycles listed here realize the minimum positive sum W. This explains why small raw gap loops cannot survive the higher wheel unchanged. It does not imply that every winding path at W survives a new prime.

## Exact replay

The following Python-style algorithm defines a deterministic complete cycle finder (in increasing x, then r state order, lower neighbor first except wrap at x=1), and acyclicity/longest paths by topological deletion. The 13-wheel witness table is reproduced by stopping at the first back-edge in the iterative depth-first scan. The 17-wheel tables are from exact typed-array enumeration of the full graph, not a random sample.

```python
from math import prod
from collections import deque

def graph(M,P):
    W=prod(P);U=[all(r%p for p in P) for r in range(W)]
    V={}
    for x in range(1,M+1):
        for r in range(W):
            if U[r] and U[(r-2*x)%W]:
                V[x,r]=[(y,(r+2*y)%W) for y in (M if x==1 else x-1,1 if x==M else x+1) if U[(r+2*y)%W]]
    return V
def cycle(V):
    color={}
    for a in V:
        if color.get(a,0):continue
        color[a]=1;stack=[[a,0]]
        while stack:
            u,i=stack[-1]
            if i==len(V[u]):
                color[u]=2;stack.pop();continue
            v=V[u][i];stack[-1][1]+=1
            if color.get(v,0)==1:
                j=next(j for j,z in enumerate(stack) if z[0]==v)
                return [a for a,i in stack[j:]]
            if not color.get(v,0):
                color[v]=1;stack.append([v,0])
    return None
def longest(V):
    I=dict.fromkeys(V,0);D=dict.fromkeys(V,1)
    for E in V.values():
        for u in E:I[u]+=1
    Q=deque(u for u in V if I[u]==0);n=0
    while Q:
        u=Q.popleft();n+=1
        for v in V[u]:
            D[v]=max(D[v],D[u]+1)
            I[v]-=1
            if not I[v]:Q.append(v)
    assert n==len(V)
    return max(D.values())
for M,L,d,h in [
    (20,403,1418,185),
    (23,199,1282,16),
    (26,226,1410,38),
    (29,1345,865,65),
    (32,907,1054,3),
    (35,2258,883,27),
    (38,2671,910,17),
    (41,1558,1040,14)]:
    V=graph(M,[3,5,7,11,13])
    c=cycle(V);assert len(c)==d
    g=[x for x,r in c];assert sum(g)==15015
    b=[int(abs(x-y)==M-1) for x,y in zip(g,g[1:]+g[:1])]
    assert sum(b)==h
    assert all(any(b[i]!=b[i%j] for i in range(d)) for j in range(1,d) if d%j==0)
    assert d&(d-1)
    del V
    V=graph(M,[3,5,7,11,13,17]);assert longest(V)==L
```

For efficient replay of the larger graphs, store unit flags, valid states, and indegrees as byte arrays, lengths as uint32, and neighbors by the formula rather than allocating objects for every arc.

## Three historical routes and the current peer connection

- [June Clebsch and truncated-octahedron cut/cycle dichotomy](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143): the projected ordering walk and the directed cycle-side register record different things. Our row phase and wrap parity likewise separate the physical winding from the surviving bit.
- [Shifted Rule90 period-36 output law](https://github.com/eliottcassidy2000/math/commit/6248164995c4892db8f756c79f07fb75fa98de5e): the root-1 primary component is nilpotent or removed, whereas odd-order factors retain a signal. Here Δ=1+S gives an exact criterion for a recurrent high-apex phase, no period-fitting heuristic.
- [Old LRC winding tournament and parity-dual scar](https://github.com/eliottcassidy2000/math/commit/e021f57d67d5a4b0b42ea79bf2751ce38e8dce40): empty arcs and winding can discriminate cyclic configurations. The new test also distinguishes a geometric winding (positive sum W) from a phase-dependent binary readout, so losing the named seam gives an incomplete certificate.

Shannon's [Fermat circular norm clock](https://github.com/eliottcassidy2000/math/commit/e990faef44dd0fe8cdd5c07db21b188a27d54e62) resolves a complementary issue: gcd of temporal period and Fermat size recovers spatial period in its recurrence, while our every-depth high witness depends only on whether the actual wrap period has an odd factor. That clock is linear-algebraic and the present cutoff is imposed by the physical prime-residue wheel. Neither alone solves Gilbreath or Fermat minimality.
