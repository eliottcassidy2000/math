# Exact residue moduli for the true 4,080-gap seed

The [quartic three-state result](https://github.com/eliottcassidy2000/math/blob/5aec9e7a77ded0770c14e980e5b11cf253449b7b/research/littlewood-gilbreath-quartic-three-state-block-fibers.md) allows coarse moment values different from those of the actual prime tape. If the moments themselves are read from the actual tape, the answer changes. After prime 159,999,997, for the next 4,080 half-gaps, divide into aligned blocks of eight and reveal each block's actual moments of degrees 0 through d. Among positive integer tapes with the actual site residues modulo an odd M, the least modulus giving **unique recovery of the whole half-gap tape** is:

| Largest local moment degree d | Least odd M | Largest ambiguous integer gap modulus | One-based witness block start for that integer modulus |
|---:|---:|---:|---:|
| 0 | 75 | 74 | 721 |
| 1 | 39 | 37 | 721, 3361 |
| 2 | 21 | 20 | 3145 |
| 3 | 13 | 12 | 25 |
| 4 | 7 | 6 | 697, 3457 |
| 5 | 3 | 2 | 353, 697, 1473, 2873, 2921 |
| 6 | 1 | none | none |

An even integer in the third column refers to a modulus imposed directly on the half-gaps, not on prime sites. At odd modulus these are equivalent because 2 is invertible. The site constraints and moments are inputs, not consequences of prime adjacency. The finite test does not extend the cooling window or prove the infinite conjecture.

## Positivity and a shrinking lattice

By the [actual continuation sieve](https://github.com/eliottcassidy2000/math/blob/abd9efd27ab11e405802590fde1e3ed967de19f6/research/fermat-gilbreath-3977-quartic-block-and-pooled-quintic.md), the half-gaps have maximum 75 and the last prime is 160,076,647. Let h be one actual block. A competitor is h+Mp, where P(X)=sum p_j X^j is divisible by (1-X)^(d+1) and every new gap is positive. The total block sum is unchanged, so no separate size cap is needed. A nonzero p can be divided by two until some coefficient is odd; positivity persists by convexity, since the original h is positive. Thus at odd M a nonunique block also gives a distinct parity history at the existing certified anchor, via the invertible Pascal map.

Existence of a nonzero p decreases monotonically with integer M: for any fixed p, lowering M moves the competing tape toward h. We only need to test each quoted last ambiguous modulus and its successor. At degree zero any unit transfer between two sites works if one gap exceeds M; if none does, every coordinate is already its least positive representative. As a concrete quartic witness, the true block at gap 697 is (11,19,26,3,13,32,3,12). For M=6 use p=(0,1,-4,5,0,-5,4,-1), leaving (11,25,2,33,13,2,27,6). This same p works at modulus 5, but no block has a competitor at modulus 7.

## Reproducer

The recursion below enumerates only the first 7-d normalized differences. Those determine the quotient polynomial Q in P=(1-X)^(d+1)Q by triangular division, since its divisor has constant 1. Every nonnegative remainder budget reserves at least one for each still unassigned gap.

```python
from math import comb,isqrt

lo,hi=159999997,160076647
base=[]
for n in range(2,isqrt(hi)+1):
    if all(n%p for p in base if p*p<=n):
        base.append(n)
g=[]; last=lo
for x in range(lo+2,hi+1,2):
    if all(x%p for p in base if p*p<=x):
        g.append((x-last)//2); last=x
assert len(g)==4080 and last==hi and max(g)==75

def witness(h,d,M):
    r=7-d
    f=[(-1)**j*comb(d+1,j) for j in range(d+2)]
    def at(j):
        return f[j] if 0<=j<len(f) else 0
    def walk(q,H):
        i=len(q)
        if i==r:
            p=tuple(sum(x*at(k-j) for j,x in enumerate(q))
                    for k in range(8))
            if any(p) and min(x+M*y for x,y in zip(h,p))>=1:
                return p
            return None
        known=sum(x*at(i-j) for j,x in enumerate(q))
        for p_i in range(-((h[i]-1)//M),(H-(7-i)-h[i])//M+1):
            w=walk(q+(p_i-known,), H-h[i]-M*p_i)
            if w is not None:
                return w
    return walk((),sum(h))

def bad(d,M):
    return [i+1 for i in range(0,len(g),8)
            if witness(g[i:i+8],d,M) is not None]
for d,t,W in [(1,37,[721,3361]),(2,20,[3145]),(3,12,[25]),
              (4,6,[697,3457]),(5,2,[353,697,1473,2873,2921])]:
    assert bad(d,t)==W
    assert bad(d,t+1)==[]
assert bad(6,1)==[]
```
