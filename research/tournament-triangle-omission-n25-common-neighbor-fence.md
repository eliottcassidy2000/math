# The sharp omission threshold reaches 25 via forced common neighbors

Extend the [large-board triangle puncturing theorem](./tournament-triangle-sharp-n-vs-3q-bound-and-31-bank.md) and Euler's degree-prefix reduction to n=25. At 25 vertices the condition n>3q is sufficient for distance n−2−q under **any** triangle omission set of edge degree at most q. Necessity on the other side is the existing three-shore obstruction. Euler's degree-only test left just q=8 with minimal switching representative sizes r=41 and 42. Both pass once actual triangles forced by common-neighbor counts are included.

## Recover the discarded term

Let d_v be degrees of the minimum-edge representative, and t_3 its number of graph triangles. Its active triangle count is exactly nr−Σd_v²+4t_3: triangles with one or three support edges are active. At most qr active reports are omitted, giving remaining weight at least r(n−q)−Σd_v²+4t_3. To prove distance 15 at q=8, need only treat sorted degree sequences with Σd_v²>17r−15.

Take the top k nonzero-degree vertices S, total degree A, and let m count all nonzero vertices of the representative. The number e(S) of internal edges is at least both A−r and ceil((A−floor(k(n−k)/2))/2). The first is from total degree outside S. The second is minimum switching: the cut of S cannot have more occupied than unoccupied edges, since switching it could then lower r. An internal edge ij has at least max(0,d_i+d_j−m−k+2) common neighbors outside S: each endpoint has at most k−1 neighbors inside and there are only m−k nonisolated vertices outside. The corresponding triangles are disjoint in the count across different internal edges, because a triangle with exactly two vertices of S contains exactly one internal edge. For each k, sum the least forced number of these amounts over all pairs in S, then take the maximum over k. Call this lower bound B(d)≤t_3.

Exactly six degree sequences evade the square-sum-only bound at r=41, and 56 at r=42. The following integer enumeration shows Σd_v²−4B(d)≤17r−15 for all of them. This suffices whether or not all listed degree sequences have actual switching-minimal realizations.

```python
from itertools import combinations
n=25
def trial(r):
    d=[]
    lim=17*r-15
    cases=0
    def triangle_floor():
        m=len(d); T=0
        for k in range(2,m+1):
            A=sum(d[:k])
            lower=max(0,A-r,(A-(k*(n-k)//2)+1)//2)
            w=sorted(max(0,d[i]+d[j]-m-k+2)
                     for i,j in combinations(range(k),2))
            T=max(T,sum(w[:lower]))
        return T
    def visit(S,Q):
        nonlocal cases
        if not S:
            if Q>lim:
                cases+=1
                assert Q-4*triangle_floor()<=lim
            return
        N=n-len(d)
        cap=d[-1] if d else (n-1)//2
        if not N or S>N*cap: return
        hi=min(cap,S)
        if Q+(S//hi)*hi**2+(S%hi)**2<=lim: return
        for x in range(hi,(S+N-1)//N-1,-1):
            d.append(x)
            m=len(d)
            rem=S-x
            if all(sum(d[:k])<=k*(k-1)+sum(min(k,y) for y in d[k:])
                   +min(rem,(n-m)*k) for k in range(1,m+1)):
                visit(rem,Q+x*x)
            d.pop()
    visit(2*r,0)
    return cases
assert trial(41)==6 and trial(42)==56
```

The prefix inequality only removes impossible sequences (bound the unknown tail's contribution by its remaining degree sum and its number of slots). The convex square bound fills the remaining degrees as unevenly as the cap permits. The advance is from the degree-square read to a second graph layer: sparse supports with many high degrees concentrate them on too few active vertices to stay triangle-free.
