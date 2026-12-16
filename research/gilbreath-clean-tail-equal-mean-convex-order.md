# Equal-mean clean CRT wheels have an exact convex order

Kaczynski's [lossless collision-free switch](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) leaves a count process. Euler's [Bernoulli factorization and clearance bound](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) compares it to a binomial. Riemann independently obtained the hazard-majorization direction in [this parallel calculation](https://github.com/eliottcassidy2000/math/blob/85ffe209a4ac2eec6dde0a6670da57ecf58d39fb/research/gilbreath-clean-crt-tail-equal-mean-majorization.md). Here the exact comparison between **two exact wheels with the same mean**, even if their common input is a mixture from the active stage and need not have a real-rooted generating polynomial.

## Two-clock identity

Write x=1/a for the deletion probability of a given site at a clean prime with a allowed start residues. From j sites a step deletes one with probability jx, for 0≤j≤m and x≤1/m. Deletion clocks commute: on count generating functions they are I+xD with D=(1-z)d/dz. For a pair x,y put s=x+y-xy, so (1-s) is their product survival factor. The exact probabilities of deleting 0,1,2 sites from j are
```
1-js+j(j-1)xy,   js-2j(j-1)xy,   j(j-1)xy.
```
Use the degenerate no-deletion rule at j=0. Thus for any common random count J after applying all the other clean clocks, and any function f on the remaining count, replacing the pair by x',y' with the same s changes the expectation by
```
(x'y'-xy) E[J(J-1) (f(J)-2f(J-1)+f(J-2)); J≥2].
```
The pure clearance payoff f(j)=1{j=0} is discretely convex, and its expectation changes by exactly 2(x'y'-xy) P(J=2). This is an equality, not a second-order approximation. It also says exactly when this swap buys nothing. For instance, no two-clock swap can increase full clearance unless the rest of the bank leaves a positive chance that precisely two sites remain.

Taking f(j)=j² gives a variance increase of exactly 2(x'y'-xy) E[J(J-1)]; the mean is fixed. Each conditional signed difference is a translate of the three-cell stencil (d,-2d,d), so the total variation of the mixture is at most this same variance increase, with equality for deterministic J. Along a sequence of balancing moves, these variance increases telescope. This gives an exact-to-exact variance certificate independently of the Bernoulli factorization.

## Majorization at fixed mean

Use additive hazards u=-log(1-x) and v=-log(1-y). Fixing u+v fixes s. Now xy=1+exp(-u-v)-exp(-u)-exp(-v), so bringing u and v together increases xy. Every mean-preserving pairwise balancing therefore increases the final count in convex order. By decomposition into such pair moves, if one hazard vector majorizes another, its final count is **smaller in convex order**. Pad by zero-hazard steps for different lengths. This gives the direction for all convex losses, including the probability of complete clearance, without a real-rootedness premise or independence of named sites. Conditional mixtures are fine provided the compared tails share the same prefix-count law and remain clean on its support.

In the relaxed clock problem with r slots, m≥2 and a fixed total hazard, the equal r-way split maximizes every convex payoff. The minimum is attained by concentrating hazard into as many full cap slots -log(1-1/m) as fit, then one residual slot and zeros. This is an envelope, not a claim that those hazards are realized by distinct primes. For actual wheels the comparison is exact whenever the prime menu hazards are majorization comparable with equal sum. A pair of menus can share a mean exactly, not merely up to floating point.

## Actual shift-30 prime clocks

Take the eleven shift-30 half-offset endpoints from the linked result. For primes above 335 the endpoint residues are distinct and all interior sites are collision-free. Two clean prime pairs give precisely the same single-site survival 1625/1632:
```
primes      eligible residues   complete clearance if J=2
337, 827    326, 816            2/266016
467, 487    456, 476            2/217056
```
The second pair raises that chance by exactly 30/133 (about 22.56%). The comparison for any common bank ahead of them is the same positive absolute difference multiplied by P(J=2). In particular the two clocks can have identical mean and nevertheless rank differently by the rare-event target. It does not predict that any particular large start passes actual primality.

### Exact replay (Python 3)
```python
from fractions import Fraction as F
from math import isqrt
E = (0,30,62,99,137,167,215,245,275,305,335)
C = []
for Q in ((337,827),(467,487)):
    assert all(p > max(E) and all(p % d for d in range(2,isqrt(p)+1)) for p in Q)
    a,b = [p-len({e%p for e in E}) for p in Q]
    assert (1-F(1,a))*(1-F(1,b)) == F(1625,1632)
    C.append(F(2,a*b))
assert C[1]/C[0] == F(163,133)
for j in range(2,40):
    def law(x,y):
        return [(1-j*x)*(1-j*y), j*x*(1-(j-1)*y)+(1-j*x)*j*y, j*(j-1)*x*y]
    x,y,x1,y1 = map(lambda a: F(1,a),(326,816,456,476))
    d = j*(j-1)*(x1*y1-x*y)
    assert [a-b for a,b in zip(law(x1,y1),law(x,y))] == [d,-2*d,d]
```

## Exhaustive physical two-prime census through 2011

Examine all 28,203 unordered pairs of distinct primes in (335,2011], a range of 238 primes. There are 28,188 distinct exact survival factors: 11 occur twice and two occur three times. Among those equal-mean groups the largest clearance multiplier is uniquely achieved by swapping (389,1867) for (587,701), both with survival 3445/3456. The third pair in the group is (467,1019). The optimal multiplier is 701568/397440 = 203/115, approximately 1.76522. An intervening common tail changes the absolute gain only by the probability of reaching two survivors; it does not change this ratio *conditional on two*. The optimality is just among two-prime comparisons in the indicated range.

```python
from collections import defaultdict, Counter
from itertools import combinations
from fractions import Fraction as F
from math import isqrt
ps = [p for p in range(336,2012) if all(p%d for d in range(2,isqrt(p)+1))]
rows = defaultdict(list)
for p,q in combinations(ps,2):
    a,b = p-11,q-11
    rows[F((a-1)*(b-1),a*b)].append((a*b,p,q))
assert (len(ps),len(rows)) == (238,28188)
assert Counter(map(len,rows.values())) == {1:28175,2:11,3:2}
w = sorted((F(max(v)[0],min(v)[0]),s,sorted(v))
           for s,v in rows.items() if len(v)>1)
assert w[-1][0] > w[-2][0]
assert w[-1][1:] == (F(3445,3456),[(397440,587,701),
                                    (459648,467,1019),(701568,389,1867)])
```
