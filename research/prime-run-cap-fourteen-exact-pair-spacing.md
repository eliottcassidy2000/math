# Exact spacing for two gap-cap-14 extremal runs

Two actual 253-prime runs with every gap at most 14 have starts separated by at least

    1089641354074891458532678102420100564818040.

This distance is sharp for admissible unions and conditionally sharp for actual primes under Dickson. No pair of actual runs is asserted. It extends the [cap-ten pair/triple separation](https://github.com/eliottcassidy2000/math/blob/32471689ed76646b647b6884dc6b02e6306563ff/research/gilbreath-gap-ten-extremal-run-pair-and-triple-separation.md) using the [difference-wheel atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/47eb001af50e649157aca174dbfcc2ba8e1b3538/abstract-concepts/difference-wheels-for-coupled-periodic-runs.md) and the [66 cap-fourteen extremizers](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md).

## Completeness and exact reflection effect

For normalized W put R_p(W)={x : x+t is nonzero mod p for all t in W}. Each extremizer forces one phase a(W) modulo M=89#. For an ordered pair of templates U,V, a positive displacement is d=d_0+Mk with 1≤d_0≤M the least positive representative of a(V)-a(U). At a larger prime the union is admissible precisely when d mod p belongs to R_p(V)-R_p(U). Keeping the ordered template pair is essential. Primes above 506 cannot exclude a union of at most 506 sites.

At the winning displacement, k=45843459; therefore certification needs only 0≤k≤45843459. Four small difference wheels, at 101,107,103,113, already have product 125782673, greater than that bound. For each named pair, enumerate the allowed k through those four CRT filters, truncate, and test the remaining primes through 503. Exactly two ordered pair records survive across that entire k range, distinct by 10 in physical start distance. The smaller record has diameters (1790,1800) and residue 9468191951945941778564272536023750 mod M. Reflecting the whole pair reverses the diameter order and changes the start distance by +10, because reflection interchanges the two right endpoints with the two left endpoints. The midpoint-to-midpoint distance does not have this asymmetry. Thus reflection must not be quotiented out before minimizing distances between *starts*.

Actual 253-prime starts exceed 10^56 by [the finite-height exclusion](https://github.com/eliottcassidy2000/math/blob/a98e294f84e83f60e772864cf0c2e92e0bb7e9fc/research/prime-run-cap-fourteen-starts-through-10e56.md), so every marked prime exceeds the sieving primes. The necessary admissibility condition above applies even before proving that the two ranges are disjoint. For sufficiency under Dickson, the minimizing union is itself admissible. Simultaneous primality at a sufficiently large translation makes each component a genuine maximal run by the automatic guards in the same finite-height note.

## Replay on the 66 normalized winners

```python
from math import isqrt, prod
Q=[p for p in range(2,507)
   if all(p%d for d in range(2,isqrt(p)+1))]
M=prod(p for p in Q if p<=89)
first=(101,107,103,113)
tail=tuple(p for p in Q if p>89 and p not in first)
K=45843459
assert prod(first)==125782673>K
records=[]
for W in winners:
    R={p:set(range(p)) - {(-w)%p for w in W} for p in Q}
    a,m=0,1
    for p in Q:
        if p>89: break
        r,=R[p]
        a+=m*((r-a)*pow(m,-1,p)%p)
        m*=p
    records.append((W,a,R))
kept=[]
for U,a,R in records:
    for V,b,S in records:
        d0=(b-a)%M or M
        roots,mod={0},1
        for p in first:
            rhs={(y-x-d0)*pow(M,-1,p)%p for x in R[p] for y in S[p]}
            inv=pow(mod,-1,p)
            roots={v for x in roots for r in rhs
                   if (v:=x+mod*((r-x)*inv%p))<=K}
            mod*=p
        for k in roots:
            d=d0+M*k
            if all(any((r+d)%p in S[p] for r in R[p]) for p in tail):
                kept.append((d,U[-1],V[-1],d0,k))
kept.sort()
d=1089641354074891458532678102420100564818040
assert [x[:3] for x in kept]==[(d,1790,1800),(d+10,1800,1790)]
assert kept[0][3:]==(9468191951945941778564272536023750,K)
```
