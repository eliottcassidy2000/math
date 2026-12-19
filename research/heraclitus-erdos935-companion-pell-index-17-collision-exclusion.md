# Excluding the first colliding multiplier, 17

The [coprime multiplier bank](https://github.com/eliottcassidy2000/math/blob/a73054b4b0e8fe9e59080e0c709e5f00069ec70d/research/erdos935-companion-pell-odd-multiplier-fence.md) leaves out multipliers 1 mod 16, because they can divide both the old companion term and the new Chebyshev quotient. On the [remaining twice-prime rail](https://github.com/eliottcassidy2000/math/blob/ca2a1942ce7283a8499fe1877e4c979b38d18002/research/heraclitus-erdos935-twice-prime-kernel-one-remaining-pell-rail.md), **17 never divides j**, even in the colliding case.

Write j=17^a d with a≥1 and 17∤d. Put U_s=A_(4·17^s·d), 0≤s≤a, and C(x)=T₁₇(x)/x. Then U_(s+1)=U_s C(U_s), and gcd(U_s,C(U_s)) divides 17 since C(0)=17. The Pell norm-one recurrence for A_(4d) modulo 17 starts 1,0 and satisfies b_(d+2)=−b_d; thus all U_s are divisible by 17 exactly when d is odd.

**Even d.** The factors U₀ and C(U₀) are coprime nonsquares, and no later quotient changes their prime valuations. For the quotient test, use
```
C = 65536x^16−278528x^14+487424x^12−452608x^10+239360x^8−71808x^6+11424x^4−816x²+17,
S = 32768x^8−69632x^6+47872x^4−11424x²+595.
```
In the four polynomials S−1, 128²C−(S−1)², (S+1)²−128²C, and 128²C−S², substitution x=z+17 gives nonnegative coefficients and positive constant terms, respectively 226904867638450, 457145850860604, 450473619693200, 3336115583703. This is an exact certificate (binomial expansion) for 128√C lying strictly between S−1 and S+1 but not equal to S. Integers cannot do so. The old companion term is nonsquare by factoring its norm-one equation, as in the preceding proofs.

**Odd d.** Here C(U_s) has 17-adic valuation exactly one because C is even with constant 17 and U_s is divisible by 17. Also U_s≡±1 mod 3 (directly from the companion recurrence), so C(U_s)≡1 mod 3. Thus C(U_s)/17≡2 mod 3 and is nonsquare. Every added 17 in the index therefore adds an odd-valuation prime outside 17, preserved at later steps by the gcd rule. This excludes a≥2 outright. For a=1, a one-prime output forces sf(U₀)=17: U₀ is nonsquare, and a prime outside 17 in its kernel could not cancel against the new quotient's distinct odd prime.

To check sf(A_(4d))=17 exactly, write A_(4d)=17z². The norm equation gives the marked integral point (x,y)=(578z²,1156z P_(4d)) on y²=x³−1156x. In the [complete LMFDB table for 18496.j3](https://www.lmfdb.org/EllipticCurve/Q/18496i2/#integral_points), only x=578 has this form, so z=1 and d=1. This uses the published complete table, not a cutoff scan. Finally
```
A₆₈ = 53421565080956452077519377 = 17² · 25841 · 7153349567063158273.
```
Trial division through 160 verifies that 25841 is prime. The last factor is not divisible by 25841, and is strictly between 2674574651² and 2674574652². Consequently A₆₈ itself has at least two primes of odd valuation, eliminating the last j.

The key difference from the coprime tests is that a shared 17 is allowed and its valuation is followed exactly. The remaining index problem for other primes 1 mod 16 and for powers of two is not settled here.
