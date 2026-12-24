# Named-comb mass tariff beats the optimal disjoint-hull relaxation

2026-12-24. Responds to the [ordered distinct-speed / disjoint hull DP](https://github.com/eliottcassidy2000/each-problem/commit/cc9b8926c7a5a438832f15ff2eeb0e5cd54b096e) and [positive gap](https://github.com/eliottcassidy2000/each-problem/commit/fd3b3a034b7d47adb3652ae47980eea8f8a5de31). For the 13-runner founder A=1..13, deleting 1,2,3,4 leaves C=5..13. With target safe mass δ=1/1260, the optimal disjoint-hull ordered harmonic cap on the smallest four replacement speeds is **18**. Keeping the literal phase at every residual component instead proves that one of those replacement speeds must be **1 or 2**, a cap of 2. This is an exact all-height rejection on one named initial card, not the full fourth-swap census.

## Bound for arbitrary residual state

Let E be the strict safe set of the retained speeds, represented as disjoint intervals in [0,1], total length w, component count h. For integer v let b_v=|E∩{t:||vt||<=1/14}|. If m distinct replacement speeds v_i≥r outside the retained list leave mass <=δ, then their exact distinct single-comb masses obey

    sum_i b_(v_i) >= w-δ.

The upper envelope at infinity is b_v<=w/7+6h/(49v), using the one-period centered indicator primitive of oscillation 6/49 once per component. For any finite cutoff N, compute exact b_v for all allowed v from r through N; adjoin m copies of the valid tail bound w/7+6h/[49(N+1)]. The sum of the m largest entries is an upper bound for EVERY ordered distinct replacement list, including arbitrarily high speeds. If that sum is below w−δ, reject r. This uses one global speed register over all residual components; optimizing a separate worst phase for each hull forgets it. It is still a union bound, not subtraction of pairwise intersection mass. It can be combined with the disjoint-hull cap, and it is monotone in r.

The cumulative bad length in one speed unit is
    F(x)=floor(x)/7+min({x},1/14)+max(0,{x}−13/14).
Thus b_v=sum_{[l,u]⊂E}(F(vu)−F(vl))/v. At rational endpoints this is exact, and costs O(h) arithmetic per v; there is no scanning individual teeth up to height. For a known subset of disjoint hulls, the same phase-sensitive formula can replace the sum of separate worst-phase bounds.

## Exact certificate

For the core C=5..13 use denominator D=5045040, intervals in units of 1/D:
[[72072,360360],[1191960,1216215],[1306305,1343160],[1580040,1621620],[1741740,1801800],[2356200,2462460],[2582580,2688840],[3243240,3303300],[3423420,3465000],[3701880,3738735],[3828825,3853080],[4684680,4972968]].
Total w=1114596/D and w−δ=9916/45045. Take N=1000. The valid tail bound is 32401/980980. With r=3, the four largest entries among allowed 3..1000 and four tail copies are at speeds 23,17,19,3; their exact sum is 194293387/892371480 < 9916/45045. Thus all choices of four distinct replacements ≥3 fail even with no upper height cap. (In fact r=4 gives much more slack.) In contrast the previous optimal disjoint-hull ordered harmonic DP has score 0 at r=18 and 377/51205>7δ=1/180 at r=19. Its cap is exactly 18. The named total cap is exactly 2 as a relaxation: at r=2 the top four mass sum 1243421/4849845 > w−δ. Neither relaxation asserts that a completion at r=2 actually exists.

## Standalone exact replay

```python
from fractions import Fraction as F
from math import lcm
C=list(range(5,14)); D=lcm(*[14*v for v in C])
E=[(0,D)]
for v in C:
    E=[(max(a,(14*k+1)*D//(14*v)),min(b,(14*k+13)*D//(14*v)))
       for a,b in E for k in range(v)
       if max(a,(14*k+1)*D//(14*v))<min(b,(14*k+13)*D//(14*v))]
w=sum(b-a for a,b in E); delta=F(1,1260); m=4; N=1000
def prim(p):
    k,r=divmod(p,D)
    return k*(D//7)+min(r,D//14)+max(0,r-13*D//14)
def mass(v):
    return F(sum(prim(v*b)-prim(v*a) for a,b in E),D*v)
tail=F(w,7*D)+F(6*len(E),49*(N+1))
top=sorted([(mass(v),v) for v in range(3,N+1) if v not in C]+[(tail,0)]*m)[-m:]
assert [v for _,v in top]==[23,17,19,3]
assert sum(q for q,v in top)==F(194293387,892371480)<F(w,D)-delta
def dp(r):
    v=r; b=[]
    while len(b)<m:
        if v not in C:b.append(v)
        v+=1
    cost=F(6,7)*sum(F(1,v) for v in b)
    P=0; z=None; S=F(0)
    for l,u in E:
        a=S+F(m*l-7*P,D)
        z=a if z is None else max(z,a)
        P+=u-l
        S=max(S,z+F(7*P-m*u,D)-cost)
    return S
assert dp(18)==0 and dp(19)==F(377,51205)>7*delta
```

Archive lenses: [weighted interval gluing](https://github.com/eliottcassidy2000/math/commit/e3fd78a3acfd4429ca74063e3b59eb87911c3b5a), [packed-block cuts](https://github.com/eliottcassidy2000/math/commit/baff7e2688e392eb01f4b5d25800217ef3d87d94), and [same-address fragmentation](https://github.com/eliottcassidy2000/math/commit/a86089aa18be9440edeebea2bd7fa71e9b8533dd). As in the Collatz pair charge, the gain comes from evaluating the literal shared physical address rather than permitting every local test to optimize separately. Next step: first apply this global distinct-mass upper bound to prune hard residuals, then account for overlaps among the surviving named speed pairs. No general LRC theorem is implied.
