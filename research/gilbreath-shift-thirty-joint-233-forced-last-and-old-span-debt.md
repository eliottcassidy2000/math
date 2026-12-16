# At the joint cutoff 233, the old span owes a particular site

**Finite CRT, on the leading cap-83 row only.** [Littlewood's twelve-mark comparison](https://github.com/eliottcassidy2000/math/blob/04e65562417a858623d8e219083a7306ac9be3ea/research/littlewood-gilbreath-twelve-marks-frozen-versus-joint-clearance.md) gives joint cutoff 233, and cutoff 263 when requiring the eleven-mark span to have cleared by 223. At the joint optimum, the debt is named:

- Every twelve-mark cover at 233 must assign prime 233 the half-offset class **105**, removing exactly the live sites **105 and 338**. No earlier prime may cover 105 in a cover finishing at 233. In physical offsets these are 210 and 676.
- If the full extended window must clear by 233, the minimum count of unresolved old sites at 223 is **two**, and equality forces the pair **{105,120}**. The minimum at 227 and 229 is **one**, necessarily **{105}**. The same joint wheel realizes all three minima.
- In particular, merely relaxing the old deadline from 223 to 227 or 229 is not enough to achieve joint 233. This is a divisor-cover obstruction, not a certificate of primality of any endpoint.

## Exact reduction

Use the 28 sites outside Littlewood's explicit 22-site set. Each legal residue of each of the 28 primes through 233 contains at most one of those 28 sites (checked also at 233). Consequently every prime must serve one of these sites, and every such site must be served exactly once. The choices form a perfect matching between the primes and the sites outside the 22-set. Each matching edge has an attached physical coverage mask. Require the union of those masks to be all 50 live sites, and union the subfamily of masks up to an early cap to test an early obligation. Candidate edges are legal precisely when their residue avoids all twelve endpoints. This model includes triples; it does not replace them by an arbitrary pair.

Branch on a currently unsatisfied condition with the fewest available edges: a prime, a designated site, a full-coverage obligation, or an early obligation. Try each compatible edge, removing its prime and designated site from future use. Duplicated search paths do not affect the existence decisions. Testing each legal class at 233 separately leaves only 105. Requiring site 105 before 233 while keeping that class proves impossible; requiring all other old sites except one named candidate by 223 leaves just candidate 120. The explicit witness below clears 120 at 227.

**Archive mechanisms.** [Two-window Pareto comparison](https://github.com/eliottcassidy2000/math/commit/073fb772ca835fe52b9f6ffeca421e31ddee1b50) suggests treating a deadline separately from a final count. [Distinct-prime pair packing](https://github.com/eliottcassidy2000/math/commit/689ad9418c0895dc45389413b6c16811f6d75d6e) is lifted here to the exact matching with attached masks so triples survive. [Far-prime occupancy](https://github.com/eliottcassidy2000/math/commit/fb7b9eb9e3119499bb378d93079ca203d03789d2) motivates the one-site-per-prime restriction, but it is applied only to the displayed independent set, not to the entire row.

### Standalone Python replay

```python
from math import isqrt
s=69797929287393764063439298823113
E=[0,30,62,99,137,167,215,245,275,305,335,365]
P=[p for p in range(3,234,2) if all(p%d for d in range(2,isqrt(p)+1))]
T=[x for x in range(1,365) if x not in E and
   all((s+2*x)%p for p in P if p<=83)]
R=[x for x in T if x<335]
D={2,20,48,50,68,104,119,140,170,194,209,218,224,257,308,338,344,347,350,354,359,362}
F=[x for x in T if x not in D]
P=[p for p in P if p>83]
assert len(R)==39 and len(T)==50 and len(F)==len(P)==28
for p in P:
    a=[x%p for x in F if all((x-e)%p for e in E)]
    assert len(a)==len(set(a))
bit={x:1<<i for i,x in enumerate(T)}
ALL=sum(bit.values())
K=(1<<28)-1
O=[(p,x,1<<i,1<<j,sum(bit[y] for y in T if (y-x)%p==0))
   for i,p in enumerate(P) for j,x in enumerate(F)
   if all((x-e)%p for e in E)]
def feasible(last, cap=0, early=()):
    want=sum(bit[x] for x in early)
    A=[(p2,x,a,b,m,m if p2<=cap else 0) for p2,x,a,b,m in O
       if p2!=233 or x==last]
    C=[[(a,b,m,h) for _,_,a,b,m,h in A if a==(1<<i)] for i in range(28)]
    C += [[(a,b,m,h) for _,_,a,b,m,h in A if b==(1<<i)] for i in range(28)]
    C += [[(a,b,m,h) for _,_,a,b,m,h in A if m&bit[x]] for x in T]
    C += [[(a,b,m,h) for _,_,a,b,m,h in A if h&bit[x]] for x in R]
    def f(p,v,m,h):
        if p==K and m==ALL and h&want==want:
            return True
        best=None
        for i,col in enumerate(C):
            if (p&(1<<i) if i<28 else v&(1<<(i-28)) if i<56 else
                m&bit[T[i-56]] if i<106 else (h|~want)&bit[R[i-106]]):
                continue
            a=[o for o in col if not (o[0]&p or o[1]&v)]
            if not a: return False
            if best is None or len(a)<len(best): best=a
            if len(a)==1: break
        return any(f(p|a,v|b,m|g,h|j) for a,b,g,j in best)
    return f(0,0,0,0)
assert [x for p,x,a,b,m in O if p==233 and feasible(x)]==[105]
assert [y for y in T if (y-105)%233==0]==[105,338]
assert not feasible(105,229,[105])
assert not feasible(105,223,[x for x in R if x!=105])
assert [y for y in R if y!=105 and
        feasible(105,223,[x for x in R if x not in (105,y)])]==[120]
W=[[89,15],[97,63],[101,123],[103,357],[107,102],[109,132],[113,294],[127,147],[131,228],[137,207],[139,189],[149,69],[151,345],[157,159],[163,303],[167,204],[173,222],[179,183],[181,300],[191,117],[193,363],[197,237],[199,258],[211,198],[223,288],[227,120],[229,348],[233,105]]
assert all(all((x-e)%p for e in E) for p,x in W)
def left(X,B):
    return [y for y in X if not any(p<=B and (x-y)%p==0 for p,x in W)]
assert left(T,233)==[] and [left(R,b) for b in (223,227,229)]==[[105,120],[105],[105]]
```
