# The next clean-prime swap record after the Fermat witness

**Unconditional, finite exact.** For the eleven-mark shift-30 CRT chart, [Fermat's certified swap](https://github.com/eliottcassidy2000/math/blob/b3961e3974b1e7d73442052214c4090e3a5f9b8a/research/fermat-gilbreath-equal-mean-prime-pairs-sharp-cap-exponent.md) gives gain (R_0=838860697600003) with largest prime (B_0=137438929145038172159987). Its gain is the largest possible for every cap from (B_0) up to but not including
[
H=137579315402109962385637.
]
At (H) the maximum changes to (839290832698753), from the unique improving swap (up to ordering within banks):
[
(40970509,137579315402109962385637)
  \longrightarrow (80660677,83262637).
]
Here a gain concerns clearing two named sites at the same one-site survival probability. These are conditional CRT odds, not endpoint-primality estimates.

## Parity fence and finite reduction

Sort the eligible counts as (a<c\le d<b), with banks ((a,b),(c,d)). The equal-mean identity gives
[
K=a(c+d-1)-cd>0,\quad R=\frac{a(a-1)}K,\quad
(c-a)(d-a)=a(a-1)-K.
]
If (R\ge R_0), even without knowing parity we get (R\le a(a-1)) and hence (a>335). All four primes then exceed the chart diameter and their eligible counts equal the prime minus 11; they are all even. Thus (K\ge2) is even.

Set (A=40959998), so (R_0=A(A-1)/2). To rule out every (K\ge4) through (H), set (L=A+10^6). The integer check ((L-1)(L-2)<2A(A-1)) forces (a\ge L) whenever (R\ge R_0) and (K\ge4). By AM–GM on (c-a,d-a),
[
b\ge R\{a+(a-1)(1-1/R)+2\sqrt{a(a-1)(1-1/R)}\}.
]
The right side increases with (a,R). At ((L,R_0)), since (L<R_0), the square root exceeds (L-1) and the bracket exceeds (4L-4). Directly (R_0(4L-4)>H), excluding all these branches.

For (K=2), put (u=c-a,v=d-a); they are even, (uv=(a-2)(a+1)), and (a\equiv2\pmod4). For (a>3), ((a-1)^2<uv), so (u+v>2a-2); evenness sharpens this to (u+v\ge2a). Consequently the least possible maximum eligible count is bounded below by
[
G(a)=\frac{(a-1)(4a^2-a-2)}{2}.
]
This increasing bound gives (G(40973940)+11>H). Strict improvements have (a>A), so it suffices to enumerate (a=A+4,A+8,\ldots<40973940). Factor (a-2) and (a+1) separately and use their product's divisors to list the possible (u\le v). There are 374 prime heads, then 76 even divisor pairs that fit the cap, 13 with prime (c+11), and four with both (c+11,d+11) prime. In three cases the large endpoint fails Fermat's test to base 2. The remaining one is certified by recursive Lucas tests below. At (a=A), the old witness reaches the lower bound (G(A)+11=B_0), so the old gain itself also becomes available at exactly the stated cap.

**Archive lenses applied:** The [same-mean two-site gate](https://github.com/eliottcassidy2000/math/blob/5e24a33bef15c1d7c6c8a8854a6d5376fbb430e4/research/gilbreath-collision-free-equal-mean-wheel-majorization.md) isolates the quantity optimized here. The [balanced hazard comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/064b249c3d59ba3ed7855d59fcdab3cbdec06db0/abstract-concepts/gilbreath-clean-crt-same-mean-log-hazard-majorization.md) supplies the continuous comparison; the even-sum fence is the discrete sharpening. The [fixed-mean divisor inverse](https://github.com/eliottcassidy2000/math/blob/6a6fe2492f6c56ef7d1300225d31cbb0ff9ca8f2/research/gilbreath-clean-pair-diophantine-inverse-fixed-mean.md) motivates the divisor register; here the mean is not fixed across candidates, so we first localize the head by the cap.

### Python replay

```python
from math import isqrt, gcd, prod
from collections import Counter
A=40959998
R=A*(A-1)//2
H=137579315402109962385637
L=A+10**6
G=lambda a: (a-1)*(4*a*a-a-2)//2
assert (L-1)*(L-2)<2*A*(A-1) and L<R and R*(4*L-4)>H
assert G(40973940)+11>H and G(A)+11==137438929145038172159987
def factors(n):
    r=Counter()
    d=2
    while d*d<=n:
        while n%d==0:
            n//=d
            r[d]+=1
        d += 1 if d==2 else 2
    if n>1:r[n]+=1
    return r
def prime(n):
    return n>1 and factors(n)=={n:1}
def divisors(m):
    d=[1]
    for p,k in m.items():
        d=[v*p**j for v in d for j in range(k+1)]
    return d
out=[]
C=[0,0,0,0]
for a in range(A+4,40973940,4):
    if not prime(a+11): continue
    C[0]+=1
    p=(a-2)*(a+1)
    for u in divisors(factors(a-2)+factors(a+1)):
        if u%2 or u*u>p or (p//u)%2: continue
        v=p//u
        c,d=a+u,a+v
        b=(a-1)*c*d//2
        if b+11>H: continue
        C[1]+=1
        if not prime(c+11): continue
        C[2]+=1
        if not prime(d+11): continue
        C[3]+=1
        out.append((a+11,c+11,d+11,b+11,pow(2,b,b+11)))
assert C==[374,76,13,4]
assert sorted(out)==sorted([(40960741,80025139,83909857,137523521071831427689987,84703569173930526995506),(40961933,81041053,82826101,137474610010429943941701,74136225577613588989513),(40963309,80219801,83707621,137534410910794311732161,53016259148971601845784),(40970509,80660677,83262637,137579315402109962385637,1)])
assert sum(t[-1]==1 for t in out)==1
# Primitive roots with complete recursively certified factorization of n-1.
cert={"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"29":["2",["2","2","7"]],"37":["2",["2","2","3","3"]],"43":["3",["2","3","7"]],"223":["3",["2","3","37"]],"673":["5",["2","2","2","2","2","3","7"]],"929":["3",["2","2","2","2","2","29"]],"7433":["3",["2","2","2","929"]],"222991":["3",["2","3","5","7433"]],"4801747501":["6",["2","2","3","3","3","5","5","5","5","11","29","223"]],"17035576448998261811":["6",["2","5","37","43","222991","4801747501"]],"137579315402109962385637":["5",["2","2","3","673","17035576448998261811"]]}
done={2}
def lucas(n):
    if n in done: return
    r,F=cert[str(n)]
    r=int(r)
    F=list(map(int,F))
    for q in F: lucas(q)
    assert prod(F)==n-1 and pow(r,n-1,n)==1
    assert all(gcd(pow(r,(n-1)//q,n)-1,n)==1 for q in set(F))
    done.add(n)
lucas(H)
a,c,d,b=[p-11 for p in (40970509,80660677,83262637,H)]
assert (a-1)*(b-1)*c*d==(c-1)*(d-1)*a*b
assert a*b==839290832698753*c*d
```
