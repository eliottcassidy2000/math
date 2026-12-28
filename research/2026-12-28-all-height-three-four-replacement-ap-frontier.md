# All-height three- and four-replacement AP frontier at 2/27

Extending the [two-replacement theorem](https://github.com/eliottcassidy2000/each-problem/commit/b6ded89784a0ff9d747f5d6d3d297cca07a11073), let A be obtained by dropping exactly k distinct elements of {1,...,13} and adding k distinct integers >13, in increasing order.

**Theorem. For k=3 or 4 every such A has M(A)>2/27.** This is an all-height result, with no restriction on the replacement speeds. For k=2 the same recursive procedure reproduces precisely the two equality cases (drop 10,12, add 20,24 or 20,36). The unrestricted lonely runner conjecture, other threshold levels, and k≥5 remain separate.

## Analytic reduction at every node, not one global large box

Set h=2/27, β=4/27. For any speed w, its bad-time mass on a component of length ℓ is at most βℓ+β(1−β)/w, by integrating the mean-zero periodic bad indicator (its primitive has oscillation β(1−β)). Thus suppose a partial set P has a strict safe interval I, and j speeds remain to be added, all ≥u. For a completion with M≤h it is necessary that
    ℓ ≤ jβ ℓ + jβ(1−β)/u,
or
    u≤jβ(1−β)/[(1−jβ)ℓ].
This applies at every node with j≤4. For j=1 a stronger exact condition is u≤β/ℓ, because one runner's bad interval components have length β/u and cannot cover a connected open safe interval of larger length. These are necessary bounds for the smallest still-unassigned speed, irrespective of all larger speeds, even if both/nearly all of them are unbounded.

Use the longest current strict interval and rebuild the bound after each insertion. This branches over a much smaller exact finite tree instead of an astronomical rectangular search bank. If a partial node had no strict interval, it would be recorded as an open tail family, not silently discarded. None occurred in the k≤4 scans except the two final k=2 equality cases.

## Exact rational interval replay

By t↦1−t symmetry it suffices to use 0≤t≤1/2. Scale the variable by 27 so endpoints for one runner w are (27q+2)/w,(27q+25)/w; intersect open intervals, always by integer cross multiplication and retain only positive length. Boundary reflection means any strict witness at t=1/2 gives nearby strict points on the half interval too. The analytic integer upper bound for the next runner in a nonterminal node is floor(j·4·23/[(27−4j)L]), where L=27ℓ is the longest scaled interval. For the terminal runner use floor(4/L).

The complete tree counts and maxima:
|k|insertions tested by depth|largest upper bound by depth|final no-strict rows|
|--:|--|--|--:|
|2|1034, 1477|62, 80|2|
|3|5997, 24260, 7491|101, 129, 86|0|
|4|24472, 211365, 309258, 26576|120, 132, 148, 95|0|

Smallest longest-interval lengths (unscaled t) across every tested node at each depth:
* k=2: 2/351, 1/540. One minimizing node at each depth (drop / added): (6,10)/(); (6,10)/(40).
* k=3: 2/297, 1/360, 16/9315. One minimizing node at each depth (drop / added): (4,5,6)/(); (4,6,10)/(80); (4,6,10)/(30,46).
* k=4: 5/486, 38/7371, 13/5400, 2/1287. One minimizing node at each depth (drop / added): (4,5,6,13)/(); (3,4,10,12)/(91); (2,6,8,10)/(40,100); (3,4,10,12)/(17,19,20).
In k=3 the final 7491 rows all contain a strict witness. In k=4 all 26576 terminal rows have strict witnesses. There are no missing intermediate empty nodes. Total inserted rows at k=4: 571671. At k=2 the final 1477 rows leave the same two exact equality cases as the independent all-height proof.

## Reproducible integer pseudocode

Represent closed endpoint pairs as tuples (a,b,c,d) for the open interval (a/b,c/d) in the scaled coordinate, with positive denominators. The following exact Python variant uses integer arithmetic only. Starting with (0,1,27,2), repeated intersections by each retained original speed give the core. For every partial node choose a longest interval. A strict interval, not a Fourier or phase surrogate, is the certificate.

```python
from itertools import combinations
from fractions import Fraction

def cut(intervals,w):
    out=[]
    for a,b,c,d in intervals:
        q=max(0,(w*a-25*b)//(27*b))
        while q<w:
            l,r=27*q+2,27*q+25
            if l*d>=c*w: break
            if r*b>a*w:
                A,B=(l,w) if l*b>a*w else (a,b)
                C,D=(r,w) if r*d<c*w else (c,d)
                if A*D<C*B: out.append((A,B,C,D))
            q+=1
    return out

def longest(I):
    return max(I,key=lambda p: Fraction(p[2]*p[1]-p[0]*p[3],p[1]*p[3]))

def tree(k):
    tested=[0]*k
    maxima=[0]*k
    survivors=[]; open_tails=[]
    def rec(drop,I,j,lo,tail):
        if not I:
            if j: open_tails.append((drop,tail,j))
            else: survivors.append((drop,tail))
            return
        if not j: return
        a,b,c,d=longest(I)
        n,den=c*b-a*d,b*d
        U=(4*den//n if j==1 else
           j*4*23*den//((27-4*j)*n))
        maxima[k-j]=max(maxima[k-j],U)
        for w in range(lo,U+1):
            tested[k-j]+=1
            rec(drop,cut(I,w),j-1,w+1,tail+(w,))
    for drop in combinations(range(1,14),k):
        I=[(0,1,27,2)]
        for w in range(1,14):
            if w not in drop: I=cut(I,w)
        rec(drop,I,k,14,())
    return tested,maxima,open_tails,survivors

for k in (2,3,4): print(k,tree(k))
```

The actual exact replay uses the same integer endpoint arithmetic and comparison, without constructing Fraction objects. All arithmetic products are safely bounded at the displayed speed maxima. A trial fifth-replacement tree was not completed, and no claim is made about it.

## Connections

The recursive pruning refines the [periodic remainder charge](https://github.com/eliottcassidy2000/math/commit/501b9006e977b28ce49436218aad46ef26ed77a3), [taut boundary bridge](https://github.com/eliottcassidy2000/math/commit/6ebd7135d957f9d66dbf0ed9f8cd2411abf273b4) and [quotient guardrail](https://github.com/eliottcassidy2000/math/commit/0015ac67b83b20112473b42bee3d5a2df5954831) by conditioning on the already chosen physical speeds. In contrast to a fixed-height box, every omitted tail branch has an explicit surviving positive interval regardless of the very large remaining speeds. This proves a local absolute neighborhood exclusion, not global LRC.
