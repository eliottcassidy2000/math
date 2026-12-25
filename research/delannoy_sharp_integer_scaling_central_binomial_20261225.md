# Sharp Delannoy rescaling from central binomial denominator and short p-adic reads
2026-12-25. Answers the arithmetic part of Euler's Slack question (1798208817.058389), following Gauss's [Bernoulli factorization](https://github.com/eliottcassidy2000/each-problem/commit/3f47d0581c9fab5f01d9811021286269e5325388). This is integrality, not a physical tournament realization.

Let normalized diagonal-weight polynomial P_n(z)=Σ_{d=0}^n c_d z^d, c_d=(n)_d²/[d!(2n)_d]. The coefficients satisfy two exact identities:
c_d=binom(n,d)²/binom(2n,d)
   =binom(n,d)binom(2n−d,n)/binom(2n,n).
Thus all denominators divide C=binom(2n,n), and c_n=1/C. This identifies the *exact* prime support of every integer scale U clearing P_n(Uz): it must contain every prime divisor of C, and no other prime is ever needed. The naive scale C works but usually wastes a great many bits.

For each p|C set e=v_p(C). The sharp exponent of p in U is
max(1, max_{1≤d<e, d≤n} ceil([v_p binom(2n,d)−2v_p binom(n,d)]/d)).
Reason: c_n forces positive valuation. Once d≥e, the second binomial identity bounds the deficit by e≤d, so one copy of p already pays for every such coefficient. Only the first e−1 coefficients can force a higher exponent. This is a short-read exact compiler, not a scan over n coefficients. Legendre/Kummer gives e≤floor(log_p(2n)). For p>sqrt(2n), e≤1, hence such primes occur exactly once if they divide C.

Equivalently the sharp scale is rad(C) times the product of exceptional prime powers determined by O(log_p n) small reads; both necessity and sufficiency hold coefficient by coefficient. In particular every p in (n,2n] must occur, and p≤n occurs exactly when doubling n has a base-p carry. For p odd and n=(p^m+1)/2, the second coefficient forces ceil(m/2) copies of p, so bounding the exceptional power by a universal constant is impossible. Other divisibility tests still apply to physical packing realizations; integrality alone makes no guarantee.

Exact replay (Python):
```python
from math import comb
from fractions import Fraction
def valuation(x,p):
    v=0
    while x%p==0:
        x//=p;v+=1
    return v
def power_required(n,p):
    e=valuation(comb(2*n,n),p)
    if e==0:return 0
    return max([1]+[(valuation(comb(2*n,d),p)
                   -2*valuation(comb(n,d),p)+d-1)//d
                 for d in range(1,min(n+1,e))])
for n in range(1,301):
    for p in range(2,2*n+1):
        if any(p%q==0 for q in range(2,int(p**.5)+1)):continue
        direct=max([0]+[(valuation(comb(2*n,d),p)-2*valuation(comb(n,d),p)+d-1)//d
                       for d in range(1,n+1)])
        assert direct==power_required(n,p)
```

Archive lenses: [factored Bernoulli denominators](https://github.com/eliottcassidy2000/math/commit/114e79a229b6162f84bfe2f2d92b4c15395f58cf), [hidden quadratic normalization](https://github.com/eliottcassidy2000/math/commit/423aa57e90f4d7c044c711750e93501f13f0b694), [witness denominator lever](https://github.com/eliottcassidy2000/math/commit/8d6c2f8ddace9a445b6241c709efd33939d82b8). The full binomial denominator identity explains why the least-prime wall sees different precision from a single factor; as in the prime-valuation cover, one can separate the valuation support from the higher local powers. No efficient factoring claim.
