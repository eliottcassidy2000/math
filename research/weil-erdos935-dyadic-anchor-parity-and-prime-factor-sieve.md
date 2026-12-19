# The dyadic anchor retains a parity ledger for Erdős 935

On the [remaining twice-prime Pell rail](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), the center is q_(4j), where (1+sqrt(2))^i=q_i+P_i sqrt(2). Write j=2^a w with w odd and V=q_(2^(a+2)). Suppose q_(4j) has exactly one prime in its squarefree kernel. Then:

1. If V has k primes of odd valuation, at least k−1 of those named primes divide w to odd valuation. In particular, at a=3 no pure power of two or single-odd-prime-power index can survive. Any surviving w there is a multiple of a product of two of {257, 1409, 2448769}, hence at least 362113.
2. If V is nonsquare and gcd(w,V)=1, every prime ℓ dividing w must be a quadratic residue modulo **every** prime r dividing V. This restricts each allowed prime factor of w to exactly 2^(−ω(V)) of the reduced residue classes modulo rad(V). It is an upper sieve, not sufficiency for a surviving index.

## Proof of the parity ledger

At any odd r|V, work in an unramified extension of the r-adics containing sqrt(2); the elementary valuation computation is identical in either split factor when split. With α=1+sqrt(2), q_d=(α^d+α^(−d))/2 at the even indices in use and α is a unit. Odd-prime lifting on α^(2d)+1 gives
```
v_r(q_(d w)) = v_r(q_d)+v_r(w)  (w odd, r|q_d).
```
Thus every odd-valuation anchor prime except at most one has to cancel individually against an odd exponent of the same prime in w. A factorization into different marks cannot cancel it. The first four anchors are 17, 577, 665857, and 886731088897=257·1409·2448769. Trial division through the square roots verifies all six displayed factors are prime. Modular Pell powering checked the exact valuation identity for every one of the six anchor primes and every odd w≤399 (1200 checks).

## Quadratic-residue sieve for all prime factors, not just the least

Build w one prime factor at a time, **in nonincreasing order with multiplicity**. At a step ℓ, the preceding index is d times a product u of primes ≥ℓ. Write v=q_(d u). The quotient from the step is F_ℓ(v)=T_ℓ(v)/v, where T_ℓ is Chebyshev. Its gcd with v divides ℓ by the constant coefficient F_ℓ(0)=(-1)^((ℓ−1)/2)ℓ.

If ℓ|v, the companion order test makes ℓ split, and the order of α in a split component has its two-part fixed by d and its odd part dividing both u and ℓ−1. That odd part is one by the chosen order of the factors. Consequently ℓ divides the initial anchor V, contrary to gcd(w,V)=1. So every quotient is coprime to the cumulative product of the earlier quotients and V. Since V is nonsquare and the final squarefree kernel is prime, **every** quotient must itself be a square. Reducing it at each r|V gives a nonzero square congruent to (-1)^((ℓ−1)/2)ℓ. The r are all 1 modulo 16 by the companion order test, so the sign drops out. CRT gives the exact residue-class fraction stated above. For a=0 the allowed noncollision residue classes of ℓ modulo 17 are 1, 2, 4, 8, 9, 13, 15, 16.

The descending order uses the [earlier least-divisor collision test](https://github.com/eliottcassidy2000/math/blob/079e1c852ce8c215a04993011e3d30d9b01eff70/research/erdos935-pell-uniform-square-gap-with-dyadic-base-exceptions.md) at every stage. It adds a family of named residue cuts to the existing [Pell core-pair sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/891c48c4cce003a76f669685ea6d07487528f158/abstract-concepts/erdos-935-pell-core-pair-logarithmic-sieve.md); the [cofactor-weighted atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/e1ce425676ecda0119f02d7fc76ddacb690fe69a/abstract-concepts/erdos-935-cofactor-weighted-pell-cutoff.md) and [exact block conversion](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md) distinguish this specific odd-part classification from the full all-start bound. Neither #935 nor #367 is settled here.
