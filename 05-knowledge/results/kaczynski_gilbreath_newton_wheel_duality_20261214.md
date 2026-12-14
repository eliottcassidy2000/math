# Dual Newton wheels and a closed near-full zero enumerator

[Euler's radix recursion](https://github.com/eliottcassidy2000/abstract-structures/commit/f5bb16992cdae2a724c83e2226365bff6a8f0a4e) computes all zero counts in a prime-base Newton evaluation code, even when the degree exceeds the prime. There is also an exact complementary-dimension duality. It reduces a near-full wheel to a very low-dimensional calculation and immediately shows what a truncated prefix does to the dual.

Let N=p^h, and let C_d⊂F_p^N be the span of the evaluation rows binom(i,j), i=0,…,N−1 and 0≤j<d. Then

    C_d^⊥ = C_(N−d).

Indeed Lucas gives (−1)^(N−1−i) binom(N−1,i) ≡1 mod p for all i (for p=2 the sign is immaterial). For j<d and k<N−d the product of binom(i,j) and binom(i,k) is an integer-valued polynomial in i of degree j+k≤N−2. Its ordinary finite difference of order N−1 is exactly zero in Z. Reducing that identity mod p gives the dot product of the two evaluation rows. Unit triangular Pascal evaluation proves the required dimensions and hence equality. No division by a small-prime factorial is involved; use the integer polynomial values before reducing.

Write W_d(T)=Σ_(v∈C_d) T^(number of zero coordinates). The Fourier identity for membership in C_d gives the full enumerator

    W_d(T)=p^(d−N) Σ_(u∈C_(N−d)) (T+p−1)^(Z(u)) (T−1)^(N−Z(u)),

where Z(u) counts its zeros. To see it directly, average additive characters of the dot product over the dual; each coordinate sum is T+p−1 for zero dual coordinate and T−1 otherwise. For an initial prefix of length L, the dual of the restricted code consists exactly of those words of C_(N−d) that vanish off the prefix, then restricted to the prefix; extend a proposed test by zeros to prove this. Consequently Euler's two-group recursion can be applied to the smaller dual to impose a **hard zero tail** and then Fourier transformed on the retained prefix. Dropping the tail condition would not be valid.

## Explicit whole-period polynomials up to p missing dimensions

Put a=N−d and assume 1≤a≤p. The dual is just the ordinary degree-less-than-a evaluation code on F_p, repeated N/p times, by Lucas. The zero polynomial contributes one word with N zeros. For 0≤z<a, the exact number of other dual words with z zeros on the one-digit alphabet is

    M_a(z)=binom(p,z) Σ_(j=0..a−1−z) (−1)^j binom(p−z,j)(p^(a−z−j)−1).

Fix the z zeros and exclude any additional zero by inclusion–exclusion; the subtraction of one removes the identically zero polynomial first, and more than a−1 named zeros leave no other polynomial. Use Z=zN/p in the Fourier formula. This is a closed all-weight formula in the near-full range, not merely an asymptotic test.

For a=1 the no-zero count becomes ((p−1)^N+(p−1)(−1)^N)/p. At a=p the dual contains arbitrary functions of the least significant digit, so the primal consists of independent zero-sum conditions in each digit class: the no-zero count is [((p−1)^(N/p)+(p−1)(−1)^(N/p))/p]^p. Between them at a=2 there are p−1 nonzero constant dual words and p(p−1) affine dual words with one zero. At p=3,N=9 this reproduces 170,62,8 at dimensions 8,7,6 respectively.

This computes the exact residue contribution on Newton lattices. It does not provide uniformity in an increasing number of prime linear forms or any control of intervening primes.
