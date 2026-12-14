# Exact late-corridor anchor packing: 70 universal anchors versus 2 for the realized gap

[The universal anchor result](https://github.com/eliottcassidy2000/math/blob/4f165e6c8f10342b267d48006d5c7c69a9d0beb2/research/gilbreath_optimal_online_anchor_banks_and_multiplicative_codes_20261214.md) gives 70 anchors before launch 363589 without using which targets are composite. Here is an exact *target-conditioned* optimization. The two counts have different quantifiers.

Let N be any finite set of odd pairwise coprime composites greater than P, each with least prime factor s(n)<P. Only odd anchors a with 1<a<P are allowed, with certification by 1<gcd(a,n)<n. The minimum number of anchors is exactly the minimum number of bins partitioning N such that the product of s(n) over each bin is <P. Equivalently this is bin packing of weights log s(n) at strict capacity log P.

Proof: assign each target to one anchor that certifies it. If a single anchor certifies a subset, it contains at least one prime from each target, and those primes are distinct by pairwise coprimality. Their product is no greater than the anchor. Substituting least prime factors only decreases that product. Conversely, the product of least prime factors in a feasible bin is a legal anchor. Its gcd with each assigned target is exactly its least prime factor, since no prime from another target can occur and the anchor has exponent one there. This also proves that arbitrary prior anchors cannot outperform least-factor products in this model. Pairwise coprimality follows automatically when all targets are odd, wheel-rough for primes ≤y, and the interval width is ≤2y: any shared odd prime divides a nonzero half-difference. The [bounded rank-corridor construction](https://github.com/eliottcassidy2000/math/blob/69b145a8770ab55e3a4d19f28fa496f1057563dc/research/hardy_gilbreath_factor_bank_rank_corridors_20261214.md) produces the same disjointness on a selected menu spanning several gaps.

In (363589,363611) the wheel through 13 leaves exactly three odd labels. They are 363593=599·607, 363599=31·11729, and 363607=23·15809. The product of their three least factors is 427087>363589; the anchors 599 and 713=23·31 suffice. Thus 2 is optimal. This is a certificate for the realized labels, not a way to find the factors in advance or to prove a general prime-gap conjecture.

```python
from math import gcd, isqrt, prod
P, Q = 363589, 363611
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
assert [n for n in range(P,Q+1) if prime(n)] == [P,Q]
wheel = (2,3,5,7,11,13)
rows = [(363593,599,607),(363599,31,11729),(363607,23,15809)]
assert [n for n in range(P+1,Q) if all(n%q for q in wheel)] == [n for n,_,_ in rows]
assert all(n==p*q and p<=q and prime(p) and prime(q) for n,p,q in rows)
assert prod(p for _,p,_ in rows) == 427087 > P
assert all(any(1<gcd(n,a)<n for a in (599,713)) for n,_,_ in rows)
```
