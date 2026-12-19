# A uniform growing-discard bound for the marked fourth-anchor count

The [marked determinant argument](https://github.com/eliottcassidy2000/math/blob/36c7a073a776dfdc7646c05ffac9f263fa9ee010/research/erdos935-remainder-five-determinant-gap.md) need not fix a set of exceptional primes in advance. Keep exact track of the two discarded cofactors and use their product, rather than separate budgets. This complements the [fixed-budget coefficient-pair sieve](https://github.com/eliottcassidy2000/math/blob/d2ac0a842397f6c4e337344f3f0190b6b45f803f/research/erdos935-threshold12-two-short-coefficient-sieve.md) and does not use the announced spectral height theorem.

Fix k≥3, 0<r<k, v=k+r. Suppose every prime-power valuation retained in W⁴−1 is a multiple of k or has remainder r mod k and is at least k; discard the full prime power whenever it fails the menu. Let their discarded product be at most H. Then, uniformly for X,H≥2, the number of such exact fourth-power anchors ≤X is
```
O_(k,r)(X^(1/[2(k+v)]) H^(1−1/v) log(2H)).
```
For the original threshold-12 marked menus this costs H^(12/13) or H^(16/17), before the common logarithm. A fixed H recovers the old power exponent but does not give the newer logarithmic saving.

## Product-charged proof

The odd displaced prime powers in W−1 and W+1 are disjoint, and their valuations in W⁴−1 are unchanged. Write their separate odd discarded parts d_−,d_+, so d_−d_+≤H. Both linear factors are now A_± a_±^k where A_±=d_±·2^j b^v with odd squarefree b and j≥0. The entire 2-valuation can be absorbed here; no assumptions at 2 are used. For fixed d the count of possible A up to T is O((T/d)^(1/v)) by summing the geometric weights over j. The sum of A^(−1/k) over A>T for fixed d is O(d^(−1/v)T^(1/v−1/k)), by dyadic summation; the inequality remains valid also for d>T.

In a root shell W~Y, if either coefficient exceeds T, counting its kth root gives a tail bound
```
O(Y^(1/k) T^(1/v−1/k) H^(1−1/v)).
```
Here one sums d^(−1/v) just for the short factor whose coefficient was large, not over both cofactors. If both coefficients are small, the previous determinant lemma gives at most one root per ordered coefficient pair. Partially summing the fixed-d counts over d_−d_+≤H yields
```
O(T^(2/v) H^(1−1/v) log(2H)),
```
because sum_(d,e:de≤H)(de)^(−1/v) is at most a constant times H^(1−1/v) sum_(d≤H)1/d. The joint H-budget saves an entire power of H compared to charging d≤H on the two sides independently. Take T=Y^(v/(k+v)). Sum shells and substitute Y≤X^(1/4). This is a count for the exact anchor branch, not a lower bound on discard or a resolution of Erdős #935.
