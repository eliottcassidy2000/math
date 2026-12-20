# A genuine shifted-prime trade whose winner reverses

This realizes [Heraclitus's background reversal](https://github.com/eliottcassidy2000/math/blob/af72fb4b126eb4b7af4f85f16fde309be65f9c31/research/heraclitus-gilbreath-crossed-triple-background-reversal.md) with six distinct genuine primes. The equal-mass triples of primes are

    A = (1019568787, 254892217, 13406123)
    B = (203913779, 19371808747, 13415407).

Each weight is 1/(p−27). The same trade gives opposite strict winners with two actual prime backgrounds in the fixed-carrier crossover mass range. The statement concerns the score ordering at equal total mass, not an optimal prefix or actual consecutive-prime runs.

## Two separate reciprocal denominators

Choose (a,b,c,d)=(19,76,1,1444), so ab=cd. Let t=1/T and u=1/U, and take weights

    A=(a t,b t,(c+d)u),      B=((a+b)t,c u,d u).

The linear mass agrees identically. If t>u then the second elementary difference is ab(t²−u²)>0, and the cubic difference is ab tu[(c+d)t−(a+b)u]>0. Their ratio is exactly

    λ = [(c+d)U−(a+b)T]/(U²−T²).

Take U=T+2280 and T=2086580 k+2084300. The six shifted reciprocals are then integral, since a,b,a+b divide T and c,d,c+d divide U. Adding 27 gives six linear forms; at k=9283 the displayed primes result. This uncouples integrality from the competing moment ratio, whose limit is 1350/4560. At the selected k,

    T=19371806440, U=19371808720, λ=26151941988600/88335442564800,

so 29/100<λ<31/100 by cross-multiplication. The triples cross (A has the larger smallest weight and the larger largest weight). Each weight is <1/10^7 and their common total mass is <1/10^6.

The exact endpoint signs in Heraclitus's proof apply unchanged: at the background with q=exp(−mass)=49/100 the coefficient W+λX is negative, and at q=17/50 it is positive. Both background masses, after adding the very small common trade mass, are strictly inside the allowed crossover range. The inequalities have open margins. Realize each background arbitrarily closely in mass by a finite set of arbitrarily small fresh shifted-prime reciprocals, using divergence of the reciprocal prime sum. No claim is made that these backgrounds include the mandatory optimizer prefix. Thus the opposite orderings persist for genuine backgrounds, not just for rational traded slots.

## Exact primality replay

```python
from math import isqrt
P=[1019568787,254892217,13406123,203913779,19371808747,13415407]
assert len(set(P))==6
assert all(p%2 and all(p%d for d in range(3,isqrt(p)+1,2)) for p in P)
from fractions import Fraction
from itertools import combinations
A,B=([Fraction(1,p-27) for p in row] for row in (P[:3],P[3:]))
e2=lambda a:sum(x*y for x,y in combinations(a,2))
e3=lambda a:a[0]*a[1]*a[2]
assert sum(A)==sum(B)
assert e2(A)>e2(B) and e3(A)>e3(B)
assert Fraction(29,100)<(e3(A)-e3(B))/(e2(A)-e2(B))<Fraction(31,100)
```
