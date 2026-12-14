# Unconditional uniform Egyptian row mixing up to a growing polylogarithmic cutoff

[Euler's fixed-row equidistribution](https://github.com/eliottcassidy2000/abstract-structures/commit/2d81ca97fa9fcbb71a88cb751f98ad9f2bd6eca6) and the [joint fixed-row limit law](https://github.com/eliottcassidy2000/math/commit/262dbf363664e29d1eeef29601e7a083cc897927) leave open what happens when the residual bank grows. A fixed-angle character filter, coupled with truncated thinning, gives a first uniform bank unconditionally.

**Theorem.** Work in any fixed reduced prime progression imposing P≡1 mod 4. Write R=(log x)^(1/100). With the exception of a relative O((log x)^(-1/20)) of those primes P≤x, simultaneously for **every** r≡3 mod 4 with 3≤r≤R the full row count is
```
F(P,r)=tau(((P+r)P/4)^2)/(2 phi(r)) · (1+O((log x)^(-1/100))).
```
In particular, for almost every input in that progression all these rows succeed at once. The constants may depend on the fixed progression. This is not a pointwise theorem and not Erdős–Straus for every input.

## 1. Retain a fixed-angle subbank, not just a nontrivial residue

Use (L=\log\log x), (z=x^{1/(200L)}), and (y=\exp((\log x)^{1/10})). For each nontrivial character χ modulo a row r, use only primes
```
Aχ = { y < ℓ ≤ z : Re χ(ℓ) ≤ 0 }.
```
For any character image of order h≥2, at least one third of its roots have nonpositive real part, so the same holds among reduced classes. The [Siegel–Walfisz range and ordinary Bombieri–Vinogradov theorem](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6385-11511_2006_Article_BF02399204.pdf) apply at the stated small moduli; the classical sieve-moment precedent is [Granville–Soundararajan](https://arxiv.org/abs/math/0606039). In this application, summing reduced-class Siegel–Walfisz estimates by partial summation over [y,z] loses at most O(r) classes, which is absorbed by taking a fixed sufficiently large inverse-log power. Thus uniformly in r and χ,
```
μχ = Σ_(ℓ in Aχ) 1/(ℓ−1) ≥ .29 L,     μχ≤L+O(1)
```
for large x. Here log log z−log log y=(.9+o(1))L, which explains the lower constant. All such ℓ exceed the row cutoff and the fixed progression primes.

For ℓ∈Aχ with positive valuation e in X=(P+r)/4, the centered exponential sum on exponents −e,…,e has normalized absolute value at most
```
η = (1+sqrt(2))/3 < 1 .
```
Pair adjacent terms, leaving one term: each pair has norm at most √2 since Re χ≤0, so the bound is (e√2+1)/(2e+1)≤η. In particular the factor is uniform in the order of χ and in e. This is the gain over merely recording χ≠1.

## 2. The needed lower tail by finite thinning

Let Nχ(P) count primes from Aχ dividing X. In the CRT model, the indicators are independent Bernoulli with parameters 1/(ℓ−1). To upper-bound the actual expectation of 2^(−Nχ), thin the occupied indicators by independent fair coins and use the even Bonferroni truncation for the event of keeping none. Cut at J=2⌈10L⌉. For every subset of at most J of the primes, divisibility demands exactly one reduced progression on the product modulus (and the fixed input condition separately). Every such product is ≤z^J≤x^(.11) for large x. **Distinct subsets give distinct product moduli**, so the entire comparison with the CRT model costs a single Bombieri–Vinogradov error sum; after normalizing by the input prime count this is O_A((log x)^(-A)). This argument does not need CRT equidistribution modulo the product of the whole bank.

In the independent model the exact expectation is at most exp(−μχ/2), and the omitted elementary-symmetric tail is bounded by Σ_(j>J)(μχ/2)^j/j!, which is O(exp(−2L)). Consequently
```
Pr(Nχ < L/10) ≤ 2^(L/10) [ exp(−.145 L)+O(exp(−2L)) ]
              = O((log x)^(-.0756)).
```
There are O(R²) row-character pairs. The union bound leaves relative exceptional measure O((log x)^(-1/20)).

## 3. Read the entire row uniformly

The normalized centered divisor convolution modulo r has Fourier coefficient at χ equal to the product of the local centered sums over prime powers in PX. Every omitted local factor has modulus at most one. On the retained set of inputs, each nontrivial χ therefore contracts by at most η^(L/10). Fourier inversion at the residue −1 gives the relative error O(φ(r)η^(L/10)), which is O((log x)^(-1/100)) for r≤R. The factor-pair involution is free exactly as in the fixed-row proof, so the denominator of the main term is 2φ(r). The finitely many inputs P≤R are negligible. In particular the relative error eventually falls below one, implying simultaneous success of the full growing bank.

A larger cutoff would need better constants or a more efficient character read, not stronger input-prime equidistribution modulo the huge full CRT product. The method is unconditional but controls only almost all inputs; a fixed-progressions blind-phase obstruction is entirely consistent with it.
