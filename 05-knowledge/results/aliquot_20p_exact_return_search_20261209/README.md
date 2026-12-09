# The 220 and 820 aliquot rail: exact returns beyond the divisor shape

This builds on the archived [20r rail and signed log-zeta clock](https://github.com/eliottcassidy2000/math/commit/d7175c83091c016c285448cecccd56b6df0f6c5e) and [the four ordered-factor counts](../rh_prime_knots_explicit_cutoff_20261208/README.md). The classical pairs are not claimed new. The extra result is an exhaustive low-factor classification of their first-return partners, with an exact procedure for any prescribed odd-core factor budget.

## 1. What matches and what does not

Both 220=2²·5·11 and 820=2²·5·41 have the same exponent shape p²qr, and both have inherited F=U+S=10=3+7. The exponent pattern controls ordered factorization counts, not divisor values.

    sigma(20p)=42(p+1),  s(20p)=22p+42
    sigma(220)=504,     220 -> 284 -> 220
    sigma(820)=1764,    820 -> 944 -> 916 -> 694 -> 350 -> 394 -> 200 -> 265 -> 59 -> 1 -> 0.

The equal-sigma candidate on the prime-tail 4q rail is 4(6p+5), when 6p+5 is prime. For p=41 this is 1004=4·251, with sigma exactly 1764, just like 820. But it misses the actual next term by 60. For p=11 the miss 2p−22 vanishes. Note the cross-link: 251, the prime in that false partner of 820, becomes the parameter of a genuine amicable pair 5020↔5564 farther along the same 20p rail. This is an exact numerical coincidence, not an asserted iteration law.

## 2. Exact condition on a real partner

Let m=s(20p)=2^a u with u odd. If the pair returns, sigma(m)=42(p+1). Then a>=2, and a>=4 is impossible because sigma(m)/m>=31/16>21/11>sigma(20p)/m. If a=3, the equation becomes 55 sigma(u)=56u−140. It forces 5|u, contradicting sigma(u)/u<56/55<6/5. Hence a=2, and the exact criterion is

    11 sigma(u)=12u−60,   p=(2u−21)/11 a prime other than 2,5.

All primes dividing u are >=13, since sigma(u)/u<12/11. In particular u is coprime to 60 and to 11. Reducing the equation modulo any prime divisor of u shows gcd(u,sigma(u))=1. This is the reverse of the odd-perfect prime-factor flow in Session 177: on this rail no prime factor of u can be supplied by any of the divisor sums of its other prime-power blocks. That gives a hereditary pruning rule for building candidate odd cores; it does not limit their number of prime factors by itself.

If u is prime, the equation gives u=71 and p=11. If u=xy with x,y distinct primes, the return equation becomes

    (x−11)(y−11)=192.

The only possibilities with both x and y prime are (13,107) and (17,43); they yield p=251 and p=131. If u=x², the required equation is x²−11x−71=0 (discriminant 405), impossible over the integers. Thus the low-factor pair list is 220↔284, 2620↔2924, and 5020↔5564. See [te Riele's classical breeder paper](https://ir.cwi.nl/pub/4962/04962D.pdf) for the wider constructive context.

### Exhaustive extension to three and four factors

Here is a general finite search for fixed total prime-factor count Omega(u), counted with multiplicity. At a partial factorization write u=A v, gcd(A,v)=1, B=sigma(A), with k factors remaining. If the next prime is t, then v>=t^k and sigma(v)/v<=(1+1/t)^k. The return identity therefore forces

    12 − 60/(A t^k) <= 11 (B/A)(1+1/t)^k.

The left side increases in t and the right side decreases, with limits 12 and 11B/A. If 11B>=12A the partial factorization is immediately impossible. Otherwise the displayed inequality gives a finite stopping point. Branch over primes t and exponents up to k, strictly increasing t after its block. At k=1 the final prime is forced to be (11B+60)/(12A−11B); at k=0 check 12A−11B=60. Thus the search is exhaustive without guessing a numerical upper bound on u.

The replay finds no additional solutions when Omega(u)=3 or 4. It checks 139 and 10,141 candidate next-prime positions for those two budgets, respectively. This proves the three-pair list for all odd cores with at most four factors counted with multiplicity, not for unrestricted u.

## 3. What the 1−10/2+21/3−12/4 identity forgets

For either 220 or 820, distributing exponents across j labeled slots with units allowed gives binom(j+1,2)j². Excluding empty slots gives 1,10,21,12 ordered nonunit factorizations. The resulting coefficient in log zeta is exactly zero. This is a statement about the shape p²qr and is insensitive to the choice 11 versus 41. The previous note also realizes the same numbers as the period mean of a **different** signed prime-exponent filter; that mean cancellation does not say that the local Euler series is zero.

The aliquot comparison is a different transform of the same divisor grid: normalized sigma at 20p is (21/10)(1+1/p). It remembers the prime value, and the return requires a second, absolute constraint on the actual next integer. The shape is enough to cancel in the logarithmic sieve, not to close an aliquot orbit.
