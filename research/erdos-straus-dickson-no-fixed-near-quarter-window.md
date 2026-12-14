# Dickson rules out every fixed Erdős–Straus near-quarter window

**Conditional theorem, using Dickson's conjecture for admissible systems of affine prime forms.** For every fixed H≥1, infinitely many primes p≡1 mod 4 have no solution containing a denominator x with 0<4x−p≤4H−1. Consequently a uniform constant bound for the distance of a smallest denominator from p/4 would contradict Dickson; this is not a counterexample to Erdős–Straus itself. Compare the [near-quarter almost-all sieve](https://github.com/eliottcassidy2000/math/commit/aed014cafa68c085ce95a124a90be5bdeb71310c) and [the classical prime-denominator framework](https://arxiv.org/abs/1107.1010).

## Construction

Let m_a=4a−1 for 1≤a≤H. Choose L divisible by every a m_a and by aℓ for every a≤H and every prime ℓ≤H+1. Use the H+1 distinct affine forms
```
P(t)=4Lt+1,            R_a(t)=(L/a)t+1   (1≤a≤H).
```
They form an admissible family. Every prime ℓ≤H+1 divides all their slopes, leaving every value 1 mod ℓ. For ℓ>H+1 the H+1 forms exclude at most H+1 residue classes. Dickson gives simultaneous prime values infinitely often. Take t large so those values exceed H and are distinct.

Write p=P(t). The candidate denominators in the window are exactly x_a=Lt+a=aR_a. As p≡R_a≡1 mod m_a, every divisor of (p x_a)² is congruent mod m_a to a divisor of a². The fraction obtained by removing 1/x_a is m_a/(p x_a), in lowest terms since gcd(a,m_a)=1. A two-unit-fraction completion requires a positive divisor D|(p x_a)² with D≡−p x_a≡−a mod m_a, by the factorization (m_a y−p x_a)(m_a z−p x_a)=(p x_a)². But if d|a² has d≡−a mod m_a, so does its paired divisor a²/d, because d is invertible mod m_a. The smaller of the two is at most a, whereas the least positive member of that residue class is 3a−1>a. Contradiction.

The construction removes the entire divisor box, with both conventional solution types and all auxiliary-prime multiplicities included; it does not merely defeat a selected finite bank. The crucial move is to force a row x_a to retain its tiny divisor core a while its large prime factor is congruent to 1 in the row's own modulus. Without simultaneous primality this construction gives a sufficient test, not an unconditional lower bound.
