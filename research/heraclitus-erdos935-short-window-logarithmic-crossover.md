# The Pell-core logarithm survives short windows in Erdős #935

For a fixed block length k≥2 and retained fraction η>0, count starts n in [X,X+H], 1≤H≤X, for which the powerful part of ∏_{i<k}(n+i) is at least an η fraction of the product. Put L=log(2X). Unconditionally the count is at most
```
O_{k,η}(1 + min(H, X^(2/7)/L^(3/7) + (H/√X)^(4/5)/L^(1/5))).
```
This combines the *two-sided enumeration* in [the short-window core count](./erdos935-short-window-two-sided-core-count.md) with the *label-pair sieve* in [Hardy's local Pell sieve](./hardy-erdos935-pell-core-pair-sieve.md). The approximate crossover is now H=X^(6/7)/(log X)^(2/7), rather than X^(6/7). This is an upper bound for fixed-fraction exceptions, not a pointwise result or a claim of sharpness.

Write n+i=a_i b_i³ u_i² with a_i the exactly-once factor, b_i squarefree and disjoint from a_i, and u_i positive. Each a_i is bounded in terms of k,η: a prime ≥k of exponent one at one site does not divide the other sites, and the small primes can contribute at most their fixed squarefree product to a_i. Fix the first two a_i from this finite bank. For b_0,b_1≤Y, at every odd p not dividing a_0a_1, p|b_0 forces a_1 b_1 to be a nonzero square mod p, and p|b_1 forces −a_0 b_0 to be a nonzero square. Exactly p of p² pairs are disallowed: each axis excludes (p+1)/2, and the origin is common. The cited label-pair Selberg estimate then gives O(Y²/log(2Y)) ordered pairs in the square. The coefficient-pair Pell separation gives at most one start per pair in the enclosing dyadic band, hence applies to a shorter window without change. The small-core sieve is on coefficient labels, not on n or on a Gaussian heuristic.

If b_i>Y at either selected site, enumerate u≤O(√X/Y^(3/2)) first. Once u is named, the b interval cut out by [X,X+H] has length O(H/(X^(2/3)u^(2/3))). Bounding its integer count by length plus one and summing gives
```
O(H/(√X √Y) + √X/Y^(3/2)).
```
The elementary bound O(H+1) can also be imposed directly.

Choose
```
Y=max((√X L)^(2/7), ((H/√X)L)^(2/5),1).
```
For large X we have log(2Y) comparable to L and both large-core terms are at most Y²/L. Expanding Y²/L gives the claimed two scales. At H=X this reduces to Hardy's dyadic log saving. At H≤X^(6/7)L^(−2/7), the short exponent gets the stronger L^(−3/7) saving. This yields a crossover for the two upper-bound mechanisms only: no lower bound is asserted at either scale.
