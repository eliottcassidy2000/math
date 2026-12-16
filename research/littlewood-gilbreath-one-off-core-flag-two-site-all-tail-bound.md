# One excluded positive read is not enough to reverse the two-site binomial bound

For the [fixed leading cap-83 row and its 25-site core](https://github.com/eliottcassidy2000/math/blob/160f183cd2b98c9d4e12419e9fa8d4bd52055591/research/gilbreath-cap83-permanent-pair-collision-graph.md), condition on any one excluded site clearing, and track any two core sites. Their joint clearance is at most the matched-mean binomial probability at **every full cutoff**, and after any finite subset of primes above 335 appended to the full wheel through 335. This does not assert independence or negative association: the [single-flag example through 97](https://github.com/eliottcassidy2000/math/blob/5daf06c01508cbd4c569201e6eb90423e8f9cc3c/research/gilbreath-cap83-off-core-conditioning-sign-asymmetry.md) already breaks the stronger marginal-product bound.

Two such flags suffice at 97. For example, condition on excluded sites 20 and 50 clearing. The only allowed residue choices mod (89,97) are (20,50), which clears neither 117 nor 228, and (50,20), which clears both. Hence the joint probability is 1/2 and the matched-mean binomial gives 1/4. This independently confirms the [two-flag mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/d1cbf37cb8eb93aa9904b5ab2d243fc24076e962/abstract-concepts/gilbreath-cap83-conditional-urn-core-and-convex-order.md).

## Infinite-tail certificate

Write x for survival of the excluded site at the baseline cap 335, y for the sum of the two core singleton survivals, v for the sum of the two joint survivals involving the excluded site and one core site, w for joint survival of the core pair, and h for joint survival of all three.

On the clean tail let A,B,C denote survival of 1,2,3 named sites. Put b=B/A², c=C/A³. Conditioning on excluded clearance and multiplying the two-site discriminant by a positive factor reduces the desired sign to
```
F = 4(1−Ax)(bw−A c h) − (y−Abv)² <= 0.
```
Indeed this states that the conditional joint survival is at most the square of the conditional average survival. Complementing both bits gives the same inequality for clearance. At a clean prime let s=1/(q−12). The step multiplies b by 1−s² and c by 1−3s²−2s³. Therefore c >= b³−epsilon by telescoping the nonnegative products, where epsilon bounds the sum of 2s³+3s⁴. The sum over all odd integers q>=337 suffices. With z=325 an integral bound gives
```
epsilon = 2/z³ + 1/(2z²) + 3/z⁴ + 1/(2z³).
```
Substitute c=b³−epsilon to upper-bound F. Its derivative in b is lowest at b=1 on [0,1], since 1−Ax>=0 and the two b-dependent contributions decrease with b. For every named triple the derivative at b=1 is a positive quadratic on 0<=A<=1, as certified below. Hence insert b=1. The resulting upper bound is a negative quadratic on the same interval, also certified below. This proves the assertion for every clean tail without a prime cap or numerical root finding.

## Exact replay

There are 184,200 defined triple/cutoff cases through 335, with 3,480 equalities and no failures. The 600 omitted cases have an impossible conditioning flag. Both quadratic inequalities are strict for all 4,200 triples at the tail switch.

```python
from math import isqrt
from itertools import combinations

E = {0,30,62,99,137,167,215,245,275,305,335}
r = 69797929287393764063439298823113
P = [q for q in range(3,336,2) if all(q%d for d in range(2,isqrt(q)+1))]
R = {v for v in range(1,335) if v not in E and
     all((r+2*v)%q for q in P if q<=83)}
D = {20,308,2,50,194,119,104,209,218,170,257,68,224,140}
Q = [(q,{e%q for e in E}) for q in P if q>83]
z = 325
L, err = 12*z**4, 6*z*z+30*z+36

def positive(a,b,c):
    if c<=0 or a+b+c<=0:
        return False
    return not (a>0 and -2*a<b<0) or 4*a*c>b*b

checked = ties = 0
for e in D:
    for j,k in combinations(sorted(R-D),2):
        V = (e,j,k)
        p = [1]*8
        for q,G in Q:
            d = q-len(G)
            for m in range(8):
                buckets = {V[i]%q for i in range(3) if m>>i&1}-G
                p[m] *= d-len(buckets)
            A = p[0]-p[1]
            if A:
                disc = (p[2]-p[3]+p[4]-p[5])**2 - 4*A*(p[6]-p[7])
                assert disc>=0
                checked+=1
                ties+=disc==0
        # p[m] share denominator den; L is the error-bound denominator.
        den,x,y,v,w,h = p[0],p[1],p[2]+p[4],p[3]+p[5],p[6],p[7]
        assert positive(12*x*h-2*v*v, -4*x*w-12*h*den+2*v*y, 4*w*den)
        c = h*(L-err)
        assert positive(v*v*L-4*x*c, 4*(x*w*L+c*den)-2*y*v*L, (y*y-4*w*den)*L)
assert (checked,ties)==(184200,3480)
```

This is a statement about the conditional law of two named core sites on the fixed row. It does not bound larger conditional projections, allow extra conditioning reports, or certify endpoint primality.
