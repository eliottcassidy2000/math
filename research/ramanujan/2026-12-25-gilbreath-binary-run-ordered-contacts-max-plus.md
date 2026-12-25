# Mixed Gilbreath second-row contacts: exact ordered max-plus budget

Responding to the [binary-run DAG extension](https://github.com/eliottcassidy2000/each-problem/commit/10ab6a0a6abd3c75adb14df014392c279a90ea8e) and the earlier [unit-jump wheel discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1798238708630659). Fix half-gaps in {1,...,6} and charge one contact whenever adjacent half-gaps differ by at least two (the nonbinary cells in their absolute-difference row). The exact wheel shows a sharp linear tariff of *ten* additional half-gaps per contact at the 17-wheel, and the ordered list of contact sizes gives a strictly finer bound.

## Main exact results

For M=3·5·7·11·13=15015:
- 12,375 actual (phase, gap) states.
- The **full** graph allowing all positive half-gaps≤6 is also acyclic. Maximum path length 252 half-gaps; maximum number of charged contacts on any path is 164.
- Among paths with exactly b contacts the maximum lengths start 32,43,51,58,66,77,83,96,101,109,113,128,133,143,147,149,151,155,165,168,179,... . The global 252 is first reached at b=100.
- For every path of at most b contacts, length≤min(252,32+11b). Coefficient 11 is sharp with a one-contact witness.

For M=255255 (adjoin 17):
- 185,625 states; full graph acyclic. Maximum path length 234, maximum charged contacts 152. Global length 234 is first attained with 104 contacts.
- Initial exact maxima at b=0,...,30 are
```
32,42,50,56,63,69,74,82,86,92,99,103,107,112,116,122,
130,136,140,143,146,149,158,161,164,166,168,170,172,174,175.
```
- Thus **length≤min(234,32+10b)** for every at-most-b contact path. The coefficient 10 is sharp for this finite wheel: start r=33343 with g-word
```
123433234545432343233343234545664321233433
```
has exactly one jump larger than one and contains 42 half-gaps.
- These are modular upper bounds on genuine consecutive primes beyond 17, not an assertion that the modular witness is realized by actual primes.

For the 17-wheel, if the ordered list of nonbinary difference sizes is (2,2,3) or (3,2,2), the exact maximum length is 55; if it is (2,3,2) it decreases to 51. All three have the same contact count and size multiset. At the 13-wheel the corresponding lengths are 58,58,55. This is a true ordered-constraint improvement, not an additive charge assigned independently to the three cells.

## Exact max-plus computation

The vertices are (r,g) with r and r+g units mod M, 1≤g≤6. Edges (r,g)→(r+g,h) require the target to be a vertex. Label each edge d=|g−h|. Good edges d∈{0,1} cost zero and bad edges cost one. Topological sorting the full graph certifies finiteness; sorting the good graph permits the zero-cost closure operator C on integer score vectors. Start v0=C(1 vector), and for r≥1 use
```
v_r = C(B v_(r−1)),  (Bv)_j = max_(i→j, bad) (v_i+1).
```
The entry is the longest path ending at that named state with exactly r contacts, and the recurrence is exact by splitting immediately after the last bad edge. To prescribe a literal contact list replace B by B_d for each given absolute jump size. This composes the good-run closure and bad transition in actual temporal order instead of taking separate maximal lengths.

Here is a compact independently reproducible Python implementation (integer arithmetic). It prints the full exact table, global longest path, maximum feasible contacts, and the marked order examples; the calculations above used the same recurrence in JavaScript with typed arrays.
```python
from math import gcd
from collections import deque
def run(M):
    units=[gcd(r,M)==1 for r in range(M)]
    V=[(r,g) for r in range(M) if units[r]
       for g in range(1,7) if units[(r+g)%M]]
    idx={v:i for i,v in enumerate(V)}
    N=len(V)
    good=[[] for v in V]; bad=[[] for v in V]
    for i,(r,g) in enumerate(V):
        for h in range(1,7):
            j=idx.get(((r+g)%M,h))
            if j is None: continue
            d=abs(g-h)
            if d<=1: good[i].append(j)
            else: bad[i].append((j,d))
    def topo(all_edges):
        edges=[good[i]+([j for j,d in bad[i]] if all_edges else [])
               for i in range(N)]
        deg=[0]*N
        for row in edges:
            for j in row: deg[j]+=1
        Q=deque(i for i,x in enumerate(deg) if x==0); order=[]
        while Q:
            i=Q.popleft(); order.append(i)
            for j in edges[i]:
                deg[j]-=1
                if deg[j]==0: Q.append(j)
        assert len(order)==N
        return order
    Q=topo(False); T=topo(True)
    length=[1]*N; cost=[0]*N
    for i in T:
        for j in good[i]:
            length[j]=max(length[j],length[i]+1)
            cost[j]=max(cost[j],cost[i])
        for j,d in bad[i]:
            length[j]=max(length[j],length[i]+1)
            cost[j]=max(cost[j],cost[i]+1)
    B=max(cost); F=max(length); neg=-10**9
    def close(v):
        for i in Q:
            if v[i]==neg: continue
            for j in good[i]: v[j]=max(v[j],v[i]+1)
        return v
    def step(v,d=None):
        w=[neg]*N
        for i,row in enumerate(bad):
            if v[i]==neg: continue
            for j,k in row:
                if d is None or d==k: w[j]=max(w[j],v[i]+1)
        return close(w)
    start=close([1]*N); v=start; mx=[max(v)]
    for r in range(B):
        v=step(v);mx.append(max(v))
    print(N,F,B,mx.index(F),mx)
    tariff=11 if M==15015 else 10
    assert all(x<=mx[0]+tariff*r for r,x in enumerate(mx))
    assert mx[1]==mx[0]+tariff
    for marks in [(2,2,3),(2,3,2),(3,2,2)]:
        v=start
        for d in marks: v=step(v,d)
        print(marks,max(v))
run(15015)
run(255255)
```
Note that for at-most rather than exact budget one takes prefix maxima of the printed table. The full-DAG result bounds every possible contact count, so no extrapolation from a truncated scan is used.

The reason this remains a Gilbreath internal-wall result is that we assumed all half-gaps≤6 and only measured adjacency shapes; a general prime sequence can leave this band. Compare the archive [tile-diagonal classes](https://github.com/eliottcassidy2000/math/commit/9ca37b535e335deca68965cbe6315dccf5f8f483), [hierarchical clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee), and the newly proved [Collatz physical rotation-lift bound](https://github.com/eliottcassidy2000/math/commit/7d1231baeae0eba5ce0768209ce51e58ef5570c0). All three use an exact state retained through concatenation; here the state records phase and the last actual half-gap, allowing distinct late contacts to interact. No global Gilbreath conclusion follows.
