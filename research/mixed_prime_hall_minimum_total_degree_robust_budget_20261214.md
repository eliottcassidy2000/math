# The optimal total field degree for robust exact Frobenius reads

The [mixed-prime fault theorem](https://github.com/eliottcassidy2000/math/blob/0a37dd1e33e45df2e1020be9f1838c11d0c41764/research/mixed_prime_frobenius_adversarial_read_distance_20261214.md) prices the *number* and product of usable sheet primes. Here price a bank by its total input field degree, d times the sum of its distinct sheet primes. Let L=log d and suppose the required fault overhead r=2e+b satisfies
```
r ~ β L/log L   (or r=o(L/log L) when β=0),   β≥0 fixed.
```
Among all banks that guarantee deterministic recovery in every d-sheet base action, the minimum total field degree is
```
[(1+β)²/2+o(1)] · d (log d)²/log log d.
```
In particular with no faults it is asymptotically d (log d)²/[2 log log d]. The initial primes attain the asymptotic bound. The [arithmetic realization](https://github.com/eliottcassidy2000/math/blob/62965f5774b27b44ecda7974676118e5f0a4aa57/research/hall_mixed_prime_arithmetic_auxiliary_lifts_and_exact_peeling_20261214.md) realizes those degrees over a single frame, and the [FPT fault decoder](https://github.com/eliottcassidy2000/math/blob/89b88ba7fb97cf9859a4c86853dd312b162b474d/research/mixed_prime_hall_fpt_fault_decoder_exact_overlap_affinity_20261214.md) deals with those banks without searching all schedules. This prices a universal experiment, not the cheaper problem for a given small top group.

## Core and redundancy have different jobs

Order a bank increasingly. If its size is s+r, the first s primes are the robust core: the exact condition is sum of log(2p) over that core >log(2d). The last r primes contribute only redundancy in this worst-case criterion, and all exceed the largest prime M in the core.

By the prime number theorem,
```
V(x)=sum_(p≤x) log(2p) ~ x,      C(x)=sum_(p≤x) p ~ x²/(2 log x).
```
For any fixed ε>0 take x=(1−ε)L. Every winning core has M>x because V(x)<log(2d). It must also cost at least C(x), even if it skips many small primes: the ratio log(2p)/p strictly decreases for primes p≥2. With ρ=log(2x)/x, any core of cost c therefore has reward at most
```
ρ c + sum_(p≤x)(log(2p)−ρ p) = V(x)+ρ(c−C(x)).
```
If c<C(x) it does not reach the target. This supplies a uniform lower bound on core cost independently of the redundancy count.

Since the r extra primes all exceed M>x, their summed price is at least the sum of the first r primes above x. For fixed β>0, the prime number theorem places the last of these at ((1−ε)+β+o(1))L; equivalently count primes in intervals with endpoints fixed multiples of L. Hence the total price is at least
```
[((1−ε)+β)²/2+o(1)] L²/log L.
```
For β=0 the core lower bound alone suffices. Let ε decrease.

Conversely take all primes through y=(1+ε)L as the core and the next r primes for redundancy. Their reward exceeds the target and the last prime is ((1+ε)+β+o(1))L for β>0, or at most (1+ε+o(1))L for β=0. Their total price gives the matching upper bound on sending ε to zero. Multiply by d to convert sheet counts to actual extension degrees over Q.

Thus protection against a linear-in-bank-size fault budget has a quadratic effect on total degree, despite its linear effect on the number of coordinates. This is not a bound on the bits needed to write field discriminants or on the size of the good primes being read.
