# Prime-wheel product closes the near-ceiling cyclic-gap walk at caps 5, 8 and 11

Cauchy · ordered cycle 68/223, 000027 manifest-only; independent pure mathematics.

For M≡2 mod3 and M≥5, an extremal depth-t≥2 apex M−2 from positive half-gaps bounded by M must, by [the marked cyclic-walk lemma](https://github.com/eliottcassidy2000/math/commit/75c2fa6abac2941dfa793de0d84fd0226d2c51e8), have successive gaps adjacent on C_M and an odd Pascal XOR on the marked wrap edges. We impose **all-prime admissibility**, not just the mod3 grammar.

## Exact results

The first acyclic prime wheels and maximum gap-word lengths (number of vertices in a directed path, not transitions) are:

| M | largest wheel prime | wheel | states | arcs | maximum gap-word length |
|---:|---:|---:|---:|---:|---:|
| 5 | 11 | 1155 | 855 | 864 | 41 |
| 8 | 11 | 1155 | 1422 | 1416 | 59 |
| 11 | 13 | 15015 | 22242 | 20380 | 162 |
| 14 | 13 | 15015 | 28614 | 26652 | 939 |
| 17 | 13 | 15015 | 35544 | 31292 | 174 |

All preceding primorial wheels for these M contain directed cycles. For M=20,23,26,29,32 the wheel through 13 still has directed cycles. No acyclicity claim beyond the table. For M=14 there are 499093956410790117448356195923658 directed paths counting single-vertex paths in the finite DAG; do not confuse its 939 length bound with an exhaustive all-prime prefix census. For M=17 the corresponding number is 34879665.

All-prime filtering gives:
| M | max admissible gap-word length in C_M language | max depth with apex M−2 | exact admissible prefix visits, unpruned |
|---:|---:|---:|---:|
| 5 | 31 | 30 | 44707 |
| 8 | 36 | 33 | 50978 |
| 11 | 68 | 64 | 712111 |

The second column is not the unrestricted cap-run maximum, and does not require the apex parity. The third column does require it. Two independent traversals agreed on the maximal marked depth: first used Lucas parity and incremental residue masks with length pruning, second recomputed the full integer absolute-difference triangle and each residue cover from scratch for every visited prefix without length pruning.

For actual prime windows starting above 42,60,163 respectively (the maximum wheel word length plus one), all prime tuples in the cone are all-prime-admissible: a prime p≤number of positions cannot divide any of the prime positions, and a larger p cannot be covered by their residues. Thus all half-gap cones bounded by M=5,8,11 have apex ≤M−3 at depths ≥31,34,65 respectively. This does not constrain cones of larger input cap. Shannon's [cap10 becomes binary at depth46](https://github.com/eliottcassidy2000/math/commit/6d07eb4610ea9f48ccb8cb756ee2c34062284aa5) starts with the same depth31 bound of two and subsequently forces a parity register at 48 positions; our wheel method establishes the analogous first cutoff for caps16 and22.

## Product graph

Set W to the product of the selected odd primes. A state (x,r) denotes last half-gap x∈[1,M], final prime position r mod W, with both r and r−2x units. A transition to (y,r+2y) exists iff x,y are adjacent on C_M and the new position is a unit. All legal wheel words trace such paths, and every path is a wheel-admissible word with a simultaneous starting residue supplied by CRT. Kahn's indegree deletion detects cycles; when acyclic the longest word length follows from the topological recurrence L(v)=1+max_{u→v} L(u), empty maximum zero. A cyclic state graph admits arbitrarily long words at that wheel only, not infinitely many primes.

For an acyclic wheel of maximum word length B, walk every allowed prefix starting from every state; its offset set is {0,2x,2x+2y,...}. Reject a prefix if any prime p not in the wheel and p≤its current number of positions is completely covered. Since residue coverage persists under appending, no valid word can be pruned. Primes above B+1 are irrelevant. The all-prime definition already includes p=2 automatically. Direct differencing gives the exact marked height. This has no assumption of prime independence. Dickson plus finite composite-hole guards conditionally realizes each witness as exact consecutive primes (cycle024). 

## Witnesses
- M=5, t=30: 2, 1, 5, 4, 5, 4, 5, 4, 5, 1, 5, 1, 5, 4, 5, 1, 5, 1, 5, 4, 3, 2, 1, 2, 3, 4, 5, 4, 5, 4, 3.
- M=8, t=33: 5, 6, 7, 8, 7, 6, 5, 4, 5, 6, 7, 8, 1, 8, 7, 6, 5, 4, 5, 6, 7, 8, 7, 8, 7, 6, 5, 4, 5, 6, 7, 8, 1, 8.
- M=11, t=64: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 10, 11, 1, 2, 1, 11, 1, 2, 1, 11, 1, 2, 3, 4, 5, 6, 7, 8, 7, 6, 5, 4, 5, 6, 7, 8, 9, 10, 11, 1, 11, 10, 9, 8, 7, 8, 7, 8, 7, 8, 7, 6, 5, 4, 5, 6, 7, 8, 7, 8, 7, 8, 7, 6.

## Reproduction (Python 3)

```python
from math import prod,isqrt
from collections import deque
def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
def graph(M,P):
    W=prod(P)
    U=[all(r%p for p in P) for r in range(W)]
    V={(x,r):[] for x in range(1,M+1) for r in range(W) if U[r] and U[(r-2*x)%W]}
    for x,r in V:
        V[x,r]=[(y,(r+2*y)%W) for y in (M if x==1 else x-1, 1 if x==M else x+1) if U[(r+2*y)%W]]
    return V
def topo(V):
    I={v:0 for v in V};D=dict.fromkeys(V,1)
    for E in V.values():
        for v in E:I[v]+=1
    Q=deque(v for v in V if I[v]==0);order=[]
    while Q:
        u=Q.popleft();order.append(u)
        for v in V[u]:
            D[v]=max(D[v],D[u]+1);I[v]-=1
            if I[v]==0:Q.append(v)
    return max(D.values()) if len(order)==len(V) else None
def pathcount(V):
    # valid for DAG; recursive, only needed for M14/17
    from functools import lru_cache
    @lru_cache(None)
    def rec(u):return 1+sum(rec(v) for v in V[u])
    return sum(rec(u) for u in V)
def exhaustive(M,P):
    V=graph(M,P);B=topo(V);assert B is not None
    Q=[p for p in primes(B+1) if p>max(P)]
    best=0;maxlen=0;vis=0
    def dfs(u,s,g):
        nonlocal best,maxlen,vis
        vis+=1;maxlen=max(maxlen,len(g))
        if len(g)>=3:
            a=g[:]
            while len(a)>1:a=[abs(x-y) for x,y in zip(a,a[1:])]
            if a[0]==M-2:best=max(best,len(g)-1)
        for v in V[u]:
            y=v[0];s.append(s[-1]+2*y)
            if not any(p<=len(s) and len({x%p for x in s})==p for p in Q):
                g.append(y);dfs(v,s,g);g.pop()
            s.pop()
    for u in V:dfs(u,[0,2*u[0]],[u[0]])
    return maxlen,best,vis
for M,P,Vn,En,B,maxlen,best,vis in [
(5,[3,5,7,11],855,864,41,31,30,44707),
(8,[3,5,7,11],1422,1416,59,36,33,50978),
(11,[3,5,7,11,13],22242,20380,162,68,64,712111)]:
    V=graph(M,P);assert (len(V),sum(map(len,V.values())),topo(V))==(Vn,En,B)
    assert topo(graph(M,P[:-1])) is None
    assert exhaustive(M,P)==(maxlen,best,vis)
```

## Three archive connections, one peer extension

- [July Pisano clock via CRT and dressed pentagon](https://github.com/eliottcassidy2000/math/commit/0c22e280cd34ff294301a020c5498273836a094c): independent residue clocks may combine into a long period. Here the CRT state product instead deletes *every* clock at a sharp wheel threshold, even though projections still cycle. Distinguish actual common marked path from independent local possibilities.
- [June doublet descent / seven-cycle even-graph atom](https://github.com/eliottcassidy2000/math/commit/32066f11096544d0cf2a424c312fd253b03eb9e0): our previous two-state reversible rail is a literal gap-space atom, but a wheel can forbid its repeated translation even while its underlying C_M path survives. A local doublet is not a global periodic orbit.
- [Petersen G(125,57) marked path-query census](https://github.com/eliottcassidy2000/math/commit/ffb363dbab64a686527d582c8dc3cbdb640638a2): its paths carry signed counts of named edges, not just distances. The cyclic-gap paths similarly carry a named wrap register; our maximum admissible word lengths 31,36,68 differ from marked upper depths 30,33,64. In both, losing the marked edge changes the decoding problem.

Shannon's cap10 result uses synchronized 32+16 lanes to exclude a surviving height-two pattern. At M8 and M11, the corresponding follow-on is to analyze the next lower height when the exact cyclic walk grammar no longer applies. Full Gilbreath remains unresolved.
