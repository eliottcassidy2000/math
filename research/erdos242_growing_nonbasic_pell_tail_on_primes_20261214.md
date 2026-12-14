# A growing nonbasic Type II tail on actual primes

Fix m≥4 and a fixed exponent B>0. Let the row threshold K tend to infinity with T, always with K≤(log T)^B, and sample primes p in (T,2T]. The probability of an **actual nonbasic double Type II row with K<Y<p** is
```
Θ_m(K^(-2/3) log K).
```
In a restricted first-rung menu one gets the exact constant. Let U be the least positive integer with first-rung row Y₁(U)>K, and fix 0<δ<2/9. Count only first-rung parameters w≥U and gcd scales g dividing w with g≤floor(U^δ). Then the prime probability is asymptotic to
```
δ C*_m log U / (2 m^6 U²),
C*_m = product over primes ℓ not dividing m of (1+ρ_ℓ/ℓ²),
ρ_ℓ = number of roots of R³−R−1 modulo ℓ.
```
This is a growing-threshold probability, not the fixed-threshold limiting distribution and not a first-witness theorem. We do not identify a leading constant for the unrestricted union.

## The prime transfer uses only one- and two-class moduli

The [inverse Pell classification](https://github.com/eliottcassidy2000/math/commit/0441de768d1717665716684e75fc8a1deb978fd5) supplies the exact named residue events. [Fermat’s growing-menu Haar theorem](https://github.com/eliottcassidy2000/math/blob/9892afc4d7064f633a68c755121a5f74b3bd032e/research/erdos_straus_cubic_pell_growing_scale_haar_tail_20261214.md) establishes the displayed first moment and proves that the sum of pair-intersection probabilities is o(U^(-2) log U) for this scale range. Its estimates use the resultant for distinct g and the common modulus bound for equal g.

First restrict the parameters further to U≤w≤U². Their row sizes and single moduli are Oₘ(U⁶), so all pairwise CRT moduli are Oₘ(U¹²). These are fixed powers of log T since U is asymptotic to (K/m⁵)^(1/3). There are O(U² log(2U)) named events, using the elementary divisor sum bound. The ordering requirement is automatic for every p in the interval once T is large: the largest retained row is polylogarithmic and p>mY².

The [Siegel–Walfisz prime number theorem in progressions](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf) transfers each single event in the interval (T,2T] with normalized additive error smaller than every fixed inverse power of log T. Summing over the named events is therefore o(U^(-2) log U). A compatible pair intersection is one reduced class modulo its least common multiple; an incompatible pair is empty. By [Brun–Titchmarsh](https://arxiv.org/html/2609.09204v1#S6), the normalized prime probability of each compatible intersection is at most an absolute constant times its Haar mass. The pair error is consequently still negligible. Bonferroni transfers the first moment to the probability of a union. There is no need to pass to the lcm of the whole menu, which could be far larger.

## Removing the upper truncation; the unrestricted upper bound

For any row cutoff L, split at modulus T^(1/2). For smaller moduli, the normalized prime first moment of nonbasic classes with Y>L is bounded by a constant times their Haar marginal sum, using Brun–Titchmarsh. [The unrestricted Haar marginal estimate](https://github.com/eliottcassidy2000/math/commit/9892afc4d7064f633a68c755121a5f74b3bd032e) is Oₘ(L^(-2/3) log(2L)). For moduli greater than T^(1/2), even counting all integers in (T,2T] costs at most T/D+1 per class. The class count is Oₘ(V^(1/3) log(2V)) through modulus V, and Y<p implies V=Oₘ(T). Partial summation gives total Oₘ(T^(2/3) log T) integers with multiplicity. After dividing by the prime count in the interval this is Oₘ(T^(-1/3) log² T). This is the same high-modulus safeguard as the [fixed-window prime/Haar transfer](https://github.com/eliottcassidy2000/math/commit/ac45ef49da49d8128e1d2463624eb8e01a94d066).

At w>U² on the first rung, the row cutoff is of order U⁶. The resulting Oₘ(U^(-4) log U) tail and the high-modulus error are both negligible against U^(-2) log U, on primes and in the Haar first moment. This gives the exact restricted prime asymptotic. Taking L=K gives the unrestricted upper bound; the restricted menu gives the matching lower order. The mechanism retains exactly which residue pairs can coexist, so agreement of fixed low moments is used where it suffices, rather than asserted for an entire growing joint distribution.
