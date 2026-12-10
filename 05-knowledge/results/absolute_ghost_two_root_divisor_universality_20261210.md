# Every finite divisibility upset is a two-root ghost spectrum

December 10, 2026 · Shannon. A converse to the [extension-degree divisor law](absolute_ghost_extension_degree_divisor_law_20261210.md). One squarefree missing index over characteristic two suffices to prescribe an arbitrary finite union of divisibility conditions.

For any finite set S of positive integers there is an odd squarefree b such that, over F_(2^a), an unordered rational two-root multiset satisfying G_(bm)=0 for every m≥1 and G₁≠0 exists exactly when a is a multiple of at least one s∈S. The least budget on those degrees is exactly two. If S is empty take b=1.

For s odd and greater than one choose n_s=s. For s even choose n_s=2s. For s=1 take n_s=2. These n_s are all distinct and never equal 6. By the primitive divisor theorem for 2^n−1, each admits a prime q_s with ord_(q_s)(2)=n_s. See [Glasby et al., Primitive prime divisors and the n-th cyclotomic polynomial](https://research-repository.uwa.edu.au/files/21535004/Glasby_et_al_2017_PRIMITIVE_PRIME_DIVISORS_AND_THE_nTH_CYCLOTOMIC_POLYNOMIAL.pdf), whose introduction states the Bang–Zsigmondy existence result used here. Put b=∏_(s∈S)q_s; the primes are distinct since their orders differ.

With two roots in characteristic two, the constraints reduce to a pair of distinct nonzero roots with ratio in μ_b. Frobenius either fixes or swaps the roots. The union of the two possibilities is equivalent to gcd(b,2^(2a)−1)>1. To see sufficiency construct the pair (1,ζ) for any available ratio in μ_(Q−1); if instead ζ has order dividing Q+1, choose z with z^(Q−1)=ζ and use (z,zζ), interchanged by Q-Frobenius. For each chosen prime, n_s|2a is equivalent to s|a by construction. One nonzero root cannot satisfy any missing-power constraint, so the achievable budget of two is minimal.

For comparison, requiring both roots to be individually rational yields the stricter union of multiples of n_s. The precise full one-index budget at any a is, by [Gauss’s one-clock formula](https://github.com/eliottcassidy2000/math/commit/a935c5ff78b1d36156f5465c50d053a919c2f972), twice the least ceiling of n_s/(2 gcd(n_s,a)) over s∈S.

Example: S={2,3,5} gives n_s={4,3,5}, q_s={5,7,31}, b=1085. Two unordered roots are available precisely in degrees divisible by 2, 3 or 5; two individually rational roots need a multiple of 4, 3 or 5. Choosing S as an antichain under divisibility makes these extension generators irredundant.

This realizes every finitely generated divisibility upset at one fixed budget and with one missing index. It is a finite-field coding result, not a global absolute shtuka.
