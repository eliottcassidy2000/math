# First Type II witnesses: truncated CRT sieve beyond the full-period barrier

Fix m≥4. Keep only the rows Y≤K for which q=mY−1 is prime. Let P_m(K) denote the Haar-unit miss probability of this restricted first-witness bank, and let M_m(X,K) denote the fraction of primes X<p≤2X missing the same bank. [Parmenides's product and weighted prime-row estimate](https://github.com/eliottcassidy2000/each-problem/blob/2770f9ca4932ea5a9400e5d7c16f3c7e90f78b0e/erdos-242/prime-modulus-first-type-ii-hit-law.md) give (P_m(K)=\exp(-\Theta_m((\log K)^2))). There are two stronger transfer ranges:

1. For every fixed C and K→∞ with (\log K≤C(\log\log X)^{1/3}), **M_m(X,K)=(1+o(1))P_m(K)**, including a lower bound for misses of this restricted bank.
2. For a sufficiently small fixed η_m>0 and K→∞ with (\log K≤\eta_m(\log X)^{1/3}), **M_m(X,K)≤\exp(-c_m(\log K)^2)**. In particular, at (K=\lfloor\exp(\eta_m(\log X)^{1/3})\rfloor) there are at most (\pi(2X)-\pi(X)) times (\exp(-c'_m(\log X)^{2/3})) exceptions.

The second statement is only an upper bound on actual prime misses, but also bounds misses of the full short Type II bank. It does not claim a better exceptional-set bound than the best known unscoped Erdős–Straus results; it specifies short Y and prime row moduli. It does not force a witness for every prime.

## Truncation principle

For finitely many independent local tests of probabilities b_q, write S=Σ b_q. The elementary symmetric sums (e_j(b)) satisfy (e_j≤S^j/j!). The even and odd Bonferroni truncations bound the miss probability, and their difference at depth r is at most (e_{r+1}). Here all b_q≤2/3. Thus the product of misses is ≥exp(−3S), and at any r≥e^5 max(1,S) the truncation error is ≤exp(−4r), negligible relative to the product when S→∞. Only intersections involving at most r+1 *named* tests are required.

## 1. Relative transfer to primes

At each row there are c_q distinct unit classes giving a witness, with c_q≤2Y. For the local product take (b_q=c_q/(q-1)), so S=Θ_m(log² K). For every set of at most r+1 row primes, simultaneous hits are a union of reduced classes modulo their product. Both the largest product modulus and the total number of reduced class specifications over these truncated intersections are at most
```
exp(O_m((log K)^3)).
```
Indeed each row prime is O_m(K), r=O_m(log² K), and the latter count is at most ((1+\sum_q c_q)^{r+1}), with (sum_q c_q=O_m(K²)).

In the range of statement 1 both bounds are powers of log X with fixed exponents. Apply [Siegel–Walfisz](https://link.springer.com/book/9780387950976) to the individual classes, with arbitrarily large log saving, and sum over the specification list. This differs from the product-measure Bonferroni estimate by O((log X)^−A) for any fixed A. That error is o(P_m(K)) because (-\log P_m(K)=O_m((\log\log X)^{2/3})). The two truncations squeeze the prime miss count to the claimed relative limit. No full row-modulus period is used.

## 2. Upper bound in a much larger window

Count **integers** in (X,2X] subject to two simultaneous filters: no row hit, and no prime divisor at most z. At row primes add the forbidden class 0 to the c_q witness classes; at all other primes ≤z forbid only 0. For z≥mK their model avoidance product factors exactly as
```
P_m(K) × product_(q prime≤z)(1−1/q).
```
In fact (1-(c_q+1)/q=(1-1/q)(1-c_q/(q-1))), so adding the prime filter does not distort the unit row probabilities.

Take an even (r\asymp_m 1+(\log K)^2+\log\log X) with a sufficiently large implicit constant, and (z=X^{1/(20r)}). The stated restriction on K with sufficiently small η_m ensures z≥mK. The density sum is O_m(log²K+log log X) by the prime reciprocal sum, so the preceding Bonferroni error estimate applies. An intersection of tests is a union of exact integer classes with O(1) rounding error apiece. There are at most ((1+z+O_m(K²))^r=O_m(X^{1/4})) truncated class specifications, using z≥mK. Thus the sifted integer count is
```
O_m(X P_m(K)/log z + X^(1/4)),
```
by the elementary Mertens product estimate. Every missed input prime in the interval is counted and has no prime divisor ≤z, since z<X. Normalize by the prime count to obtain
```
M_m(X,K) ≪_m r P_m(K) + X^(-1/2).
```
For log K≥(log log X)^(1/3), log r=o(log²K), which yields statement 2 in that range. For smaller log K, statement 1 already gives the required bound. Finally p>mK² throughout, so the prime-modulus divisors represent actual ordered Type II witnesses.

## Archive crossings

- [A weighted cyclic spectral bound that keeps overlapping support marked](https://github.com/eliottcassidy2000/math/blob/3b7d443834420639600fd84d6fdcae2098dcbea3/05-knowledge/results/continuing15_20260909_universal_cubic_bound.md)
- [Square-zero Carmichael products indexed by distinct prime labels](https://github.com/eliottcassidy2000/math/blob/51185faffa4f21bd692cc664bfaaf7bb2646f315/05-knowledge/results/squarefree_cycle_inventory_20261019/SQUAREFREE_CYCLE_BRIDGES.md)
- [Signed Fermat–Collatz meetings via paired branches](https://github.com/eliottcassidy2000/math/blob/24815787454e0e9210b78c24b7c6d8a8b446f516/05-knowledge/results/odd_polygon_transport_20261205/SIGNED-FERMAT-MEETING.md)
