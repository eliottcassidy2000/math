# The deep lower tail has one slope at every fullness threshold

Complement the [deep upper-tail polygon](https://github.com/eliottcassidy2000/math/blob/9dd5e0db3a41dbc81b37314734be77d417bfbb3a/research/gauss-erdos-higher-full-deep-upper-tail-polygon.md). For fixed r≥2, write R_(k,r)=B_r(product)/product B_r and g_p=floor(k/p). Set
```
L_(k,r)= sum_(p<k) log p [g_p 1[g_p≥r]
              + sum_(j=2)^(r−1) floor(k/p^j) − (r−1)floor(k/p^r)].
```
For a uniform CRT start and each fixed 0<a<1/r, the exact rate is
```
lim_(k→∞) k^(-1) log Pr(log R_(k,r) ≤ L_(k,r)−ak) = −(r−1)a.
```
Thus unlike the upper tail there is just one slope: below the first-digit minimum one extra unit of exponent reduction costs r−1 further digits. The rate transfers to any interval of H starts if k≤(1/r−ε)log H, by relative full-period counting.

Fix a small ε₀<1/(2r) and first consider p>ε₀k, so no two of the k sites can both be divisible by p². The actual number M of multiples of p is either g_p or g_p+1. Below a prime's first-digit minimum the only possible improvement is at g_p≥r, when M=g_p and the unique deeper multiple has valuation at least r. The pooled product still qualifies, but this multiple contributes zero to the difference exponent, so the read is g_p−1. If g_p<r the first-digit minimum is already zero. If g_p≥r but M=g_p+1 the one deeper multiple cannot push the read below g_p. Thus the only purchases are one unit at cost r−1 digits, on primes p≤k/r. Conditional on M=g_p the success probability is exactly g_p/p^(r−1), since the g_p marked quotient addresses are distinct modulo p. The total available log weight in this bank is (1/r+o(1))k as ε₀→0 after k→∞.

For p≤ε₀k there are at least r multiples; the actual exponent is the number of multiples counted at depths 1 through r−1, minus r−1 times the count at depth r. Each count is within one of its floor baseline, so the small-prime contribution differs from L by O_r(ε₀k). For the upper bound on probability, at least (a−O_r(ε₀))k in log weights of successful deep hits is therefore needed. Sum over subsets of the large-prime bank, of which there are exp(O(k/log k)); the cost of each is at most exp(−(r−1) times its log weight +o(k)), because g_p is bounded for fixed ε₀. 

For the lower bound also discard the prime bands where the first-digit minimum phase has probability below a fixed tiny δ. At fixed ε₀ the condition is on finitely many intervals of p/k, and the discarded bands have vanishing normalized log weight as δ→0. These primes may be left free: their deviation from baseline is O_r(log p) per prime. On every retained prime prescribe the first-digit minimum. Then choose a subset of eligible primes of total log weight just greater than ak plus the discarded error allowance (each weight is O(log k)). Prescribe the deep hit on those primes and forbid square hits on the remaining retained primes. The first-digit prescriptions have collective cost exp(−o(k)), as do the no-square-hit conditions. Independence across the marked CRT addresses gives the matching lower bound after sending the allowance, δ and ε₀ to zero. Relative full-period counting transfers the result as stated since the exact event is periodic modulo ∏_(p<k)p^r and every qualifying residue has relative count error O(period/H).

The slope at the full gain 1/r matches the [exact-minimum leading cost](https://github.com/eliottcassidy2000/math/blob/7c43fd7b3220269edce3008c0f941553b911d6d3/research/erdos-higher-full-exact-extreme-atom-laws.md). The rate concerns the local conversion factor, not an all-start bound on either powerful-part statistic.
