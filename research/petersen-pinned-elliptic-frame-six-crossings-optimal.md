# Six Petersen crossings are optimal in the pinned elliptic frame

[Euler's all-exit elliptic construction](https://github.com/eliottcassidy2000/math/blob/5d5f05c5fd2e7ad8c7a62bc78e6701528600b92b/research/harborth-all-petersen-exits-same-elliptic-frame.md) pays all ten marked K3,3 exits in one frame, with six Petersen crossings. **Six is the exact minimum for that frame:** fix the five anchor coordinates, fix the named outer pentagon 0,1,3,2,4 and the corresponding matching, and require the five moving vertices to lie on the anchor circle, in general position with the pins. This lower bound holds for all real positions on the circle, paid or unpaid. At least one K3,3 exit has three crossings, because deleting vertex 2 and suppressing removes both interior marks 3,4, leaving six convex vertices. The elliptic witness attains the pair (6, maximum 3) simultaneously.

Compare the [two-exit optimal frame](https://github.com/eliottcassidy2000/math/blob/386c1af29fbdeb045e69ede47c195a739ea22671): allowing the moving points off the circle attains two Petersen crossings and two one-crossing exits. Six is a sharp price for this **particular circle arrangement and fixed matching**, not a general arithmetic penalty or a lower bound for arbitrary integral models of all exits.

## Finite exact proof via two interior views

There are eight boundary labels, with cyclic order starting at 0 and with 2 before 1. For each circular order, a single interior view is described by the cyclic order of the eight rays from the interior point *and their antipodes*. Start from the ray to 0. In its first open semicircle, the rays to an initial segment of the remaining labels are interleaved with the antipodes of the complementary segment. These two internally ordered lists give exactly 2^7 choices over all segment lengths. Every actual arrangement appears, even though the relaxation initially lets the two interior views vary independently.

Compute the crossing count by classifying each independent edge pair according to whether its endpoints include none, one, or both interior labels. For the zero-interior contribution use the circle order. From the 128 possibilities for each interior view take the minimum of its one-interior count, subject to all signs from pairs of the three fixed boundary anchors. Summing gives a lower bound of 5, with only four circular orders left below 6. Each has one boundary crossing and minimum two from each single view.

For the four remaining orders, glue the two views through the actual baseline from 3=(0,0) to 4=(43/867,0). Vertex 1 is last in every remaining circular order, and vertex 2 is above the baseline. The signs of y among the boundary labels are therefore one positive block followed by one negative block, with the cut after 2 and before 1. A chord from a to b can change orientation sign between the two interior views only if y_a,y_b have opposite signs, and then only in the direction `sign_at_3 = -sign(y_a)`, since
`orient(a,b,4)−orient(a,b,3)=−(43/867)(y_b−y_a)`.
The two-interior crossing count is now computable from the retained labels. The following exact enumeration gives minimum extra counts 1,1,2,2. It only uses **necessary** inequalities in the second stage, so it cannot turn a real configuration into a false exclusion.

## Exact replay (Python 3)

```python
from itertools import permutations, combinations, product

E=[(0,1),(5,7),(5,8),(0,4),(6,7),(1,3),(6,9),(2,3),
   (2,4),(8,9),(0,5),(1,6),(2,7),(3,8),(4,9)]
P=[(30537209023125,22719800025000),
   (30537209023125,-22719800025000),
   (-34871997031221,15253008593472),(0,0),(1887731201875,0)]
S=[e+f for e,f in combinations(E,2) if len(set(e+f))==4]
G=[[p for p in S if set(p)&{3,4}==b] for b in
   [set(),{3},{4},{3,4}]]
def plus(x): return 1 if x>0 else -1
def sign_anchor(i,j,k):
    a,b,c=P[i],P[j],P[k]
    return plus((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))
def count(E,sgn):
    return sum(sgn(a,b,c)*sgn(a,b,d)<0 and sgn(c,d,a)*sgn(c,d,b)<0
               for a,b,c,d in E)
best=5
low=[]
for tail in permutations([1,2,5,6,7,8,9]):
    if tail.index(2)>tail.index(1):continue
    order=(0,)+tail
    loc={v:j for j,v in enumerate(order)}
    def orient0(a,b,c):
        return 1 if (loc[b]-loc[a])%8 < (loc[c]-loc[a])%8 else -1
    core=count(G[0],orient0)
    if core>5:continue
    vals=[[],[]]
    for m in range(128):
        h=m.bit_count();a,b=1,h+1
        pos={0:0}
        for p in range(1,8):
            if m>>(p-1)&1:
                pos[order[a]]=p;a+=1
            else:
                pos[order[b]]=p+8;b+=1
        ps={(a,b):1 if (pos[b]-pos[a])%16<8 else -1
            for a,b in permutations(order,2)}
        for t,v in enumerate([3,4]):
            if any(ps[i,j]!=sign_anchor(i,j,v) for i,j in combinations(range(3),2)):
                continue
            def sgn(a,b,c):
                z=(a,b,c)
                if v not in z:return orient0(*z)
                i=z.index(v);return ps[z[(i+1)%3],z[(i+2)%3]]
            vals[t].append((count(G[t+1],sgn),ps))
    if any(not v for v in vals):continue
    lim=[min(x[0] for x in a) for a in vals]
    assert core+sum(lim)>=5
    if core+sum(lim)!=5:continue
    assert order[-1]==1
    counts=[]
    for A,B,cut in product(*(list(x[1] for x in a if x[0]==n)
                             for a,n in zip(vals,lim)),range(loc[2]+1,loc[1]+1)):
        def y(i):return 1 if loc[i]<cut else -1
        if any(A[i,j]!=B[i,j] and (y(i)==y(j) or A[i,j]==y(i))
               for i,j in permutations(order,2)):continue
        def sgn(a,b,c):
            z=(a,b,c)
            if 3 in z and 4 in z:
                v=next(i for i in z if i not in (3,4))
                return (1 if (z.index(4)-z.index(3))%3==1 else -1)*y(v)
            for v,ps in [(3,A),(4,B)]:
                if v in z:
                    i=z.index(v);return ps[z[(i+1)%3],z[(i+2)%3]]
            return orient0(*z)
        counts.append(count(G[3],sgn))
    low.append((order,len(counts),min(counts)))
assert [x[1:] for x in low]==[(46,1),(74,1),(54,2),(18,2)]
```

For the convex lower bound on the worst suppression, in any six-vertex convex drawing of K3,3 a crossing is contributed by a choice of two from each shore whose two shores do not alternate on the circle. Place the three B vertices into the three gaps between the A vertices. If the gap counts are (u,v,w), their sum is 3. For each A pair the number of alternate B pairs equals the assigned gap count times its complement. Thus the number of crossings is 9−[u(3−u)+v(3−v)+w(3−w)]≥3, with equality at (1,1,1). Euler's paid witness realizes the upper bound on the largest of the ten exit counts.
