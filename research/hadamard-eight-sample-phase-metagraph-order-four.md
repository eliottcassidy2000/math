# Eight-sample phase metagraph for the order-four nilpotent decimal clock

2026-12-22. An alternative to compressing hundreds of individual phase tests to tiny neighborhoods: retain the transient polytope nodes and the decimal and final-Pascal edges simultaneously.

**Theorem.** If gcd(q,10)=1, q|(10^D-1)^4 but q does not divide 10^D-1, every reduced u/q contains an outside-6/7 digit by position 9D+2.

Let H=10^D-1 and c(l)=(10^l H^i u/q mod 1)_(i=1,2,3). Under the assumption of a clean prefix of length 9D+2, the eight binomial samples f_l(j)=sum c_i(l) binom(j,i), j=1,...,8, lie in the centered arc [-3/25,3/25] for l=0,...,D, since they are differences of tails whose first two digits are clean. Also c(l+1)=10c(l), and c(D)=Jc(0) with J=I+upper shift. These are genuine physical identities modulo one.

## Seven-cell exact metagraph
Use v_i=f(i) centered in [-3/25,3/25], i=1,2,3, and c=(v1,v2-2v1,v3-3v2+3v1) modulo one. Starting with that cube, intersect the jth linear form with each possible translate of the arc, j=4,...,8. The successive exact polytope counts are 3,7,7,7,7; vertex counts 24,48,58,66,80. The final coordinate-wise boxes (rational lifts, interpreted mod one) are:
```
0: [-210/1750,-357/3500]  [1134/3500,300/875]  [-587/875,-2321/3500]
1: [-84/700,-262/9000]  [1604/9000,778/2800]  [-1447/2800,-4281/9000]
2: [10/375,47/1000]  [26/1000,19/375]  [-132/375,-339/1000]
3: [-89/800,89/800]  [-82/800,82/800]  [-30/800,30/800]
4: [-47/1000,-10/375]  [-19/375,-26/1000]  [339/1000,132/375]
5: [262/9000,84/700]  [-778/2800,-1604/9000]  [4281/9000,1447/2800]
6: [357/3500,210/1750]  [-300/875,-1134/3500]  [2321/3500,587/875]
```

Even the outer boxes suffice: directed edges for multiplication by 10, computed by coordinate interval intersections modulo one, are
```
0 -> 0
1 -> 3
2 -> empty
3 -> 0,2,3,4,6
4 -> empty
5 -> 3
6 -> 6
```
The J comparison edges are 1->5, 3->3, 5->1, and no other. The path of length D through the first graph must have endpoints linked by J. Since D>=1, a path starting in 1 or 5 enters 3 and can never reach 5 or 1; the other noncentral nodes have no J edge. A path from 3 to 3 cannot leave 3 because every outgoing branch other than its loop ends in a sink or an isolated self-loop. So all c(l) lie in the central box 3. This is the essential gluing step; using the envelopes separately would miss it.

## Exact triangular cleanup
Central c3 has |c3|<=30/800, so its ten-step modular identity lifts over R because 11*30/800<1. J fixes c3, whence (10^D-1)c3(0)=0 and all c3(l)=0. Now centered f_l(j) for j=0,...,8 (f(0)=0) is quadratic mod one. Its second differences have magnitude <=12/25, and are congruent to the central c2, bounded by 82/800. Their difference is strictly less than one in absolute value, so the real second differences are exactly c2. In particular f(8)-2f(4)+f(0)=16c2, giving |c2|<=9/(25*16)=.0225. Again ten-step transport lifts and J now fixes c2, so c2=0. Finally the linear phase has all centered first differences equal to c1 (their difference from c1 has magnitude <1), hence |c1|<=3/(25*8). Ten-step transport and seam equality force zero. Therefore H u/q is integral, contradicting q not dividing H.

## Independent rational vertex replay
```python
from itertools import combinations
from fractions import Fraction as F
from math import comb,ceil,floor
C=[(1,0,0),(-2,1,0),(3,-3,1)]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def det(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def vertices(L):
    out=set()
    for t in combinations(L,3):
        A=[a for a,b in t]; d=det(*A)
        if not d: continue
        v=tuple(F(det(*[tuple(b if j==i else a[j] for j in range(3)) for a,b in t]),d) for i in range(3))
        if all(dot(a,v)<=b for a,b in L): out.add(v)
    return out
def bounds(V,a):
    v=[dot(a,x) for x in V]
    return min(v),max(v)
w=F(3,25)
L=[(tuple(s if i==j else 0 for i in range(3)),w) for j in range(3) for s in (-1,1)]
P=[(L,vertices(L))]
for j in range(4,9):
    a=tuple(sum(comb(j,k+1)*C[k][i] for k in range(3)) for i in range(3))
    N=[]
    for L,V in P:
        lo,hi=bounds(V,a)
        for k in range(ceil(lo-w),floor(hi+w)+1):
            L1=L+[(a,k+w),(tuple(-x for x in a),w-k)]
            V1=vertices(L1)
            if V1:N.append((L1,V1))
    P=N
B=[tuple(bounds(V,a) for a in C) for L,V in P]
def hit(a,b): return ceil(a[0]-b[1])<=floor(a[1]-b[0])
E=[[k for k,b in enumerate(B) if all(hit((10*x[0],10*x[1]),y) for x,y in zip(a,b))] for a in B]
J=[[k for k,b in enumerate(B) if all(hit((x[0]+a[i+1][0],x[1]+a[i+1][1]) if i<2 else x,b[i]) for i,x in enumerate(a))] for a in B]
assert E==[[0],[3],[],[0,2,3,4,6],[],[3],[6]]
assert J==[[],[5],[],[3],[],[1],[]]
```
The same counts and boxes were independently computed by homogeneous rational polytope edge clipping and direct vertex enumeration. Archive joins: [rooted cover closure](../session203/rooted-cover-closure/PROOF.md), [Sun binomial period audit](../04-computation/sun_2468_local_density_independent_audit_thm4027.py), [Syracuse transfer nilpotent index](../01-canon/theorems/THM-4821-syracuse-ulam-finite-section-mod-2k-is-rank-one-plus-nilpotent-index-k-minus-1-jordan-type-binomial-mixing-singular-gap.md). Here the actual polytope-node edges supply the finite comparison, and descending rank cleanup is done on one marked orbit. This is an explicit alternative horizon, not a claim that it beats every sparse-filter constant or establishes a pi approximation supply.