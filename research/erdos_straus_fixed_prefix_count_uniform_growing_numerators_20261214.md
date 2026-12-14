# The attainable-row asymptotic is uniform for growing numerators

Let A_m(K) count row indices Y≤K that can be forced as the first Type II row for infinitely many primes in the fixed +1 prefix. The [fixed-m subgroup sieve](https://github.com/eliottcassidy2000/math/blob/6110e9b2489a850b74ca9657ab48874b7ba33554/research/erdos_straus_full_prefix_all_numerators_subgroup_sieve_20261214.md) gives its asymptotic at each fixed m. Uniformly for
```
4 ≤ m ≤ (log log K)^(1+ε(K)),     ε(K) → 0,
```
the same formula holds with a uniform relative o(1):
```
A_m(K) ~ [m/φ(m) · sum_(1≤s<m, gcd(s,m)=1) 1/s] K/log K.
```
This counts attainable row indices, not input primes; it adds a growing-numerator regime, not an unrestricted Erdős–Straus assertion.

## Small cofactors are uniformly compatible with probability tending to one

Put U=log log K and S=floor(U/(log U)^2). First take 3≤s≤S, gcd(s,m)=1, and count prime candidates q≤X=(mK−1)/s in the required class mod m. Here X is between K and K times a polyloglog factor. Since q>m implies the shared overlap is exactly s at sufficiently late rows, it suffices for compatibility that Y=(sq+1)/m have one prime factor congruent to −1 mod s; take that factor and 1 as the primitive pair. Thus an incompatible prime avoids all these helpers. Cofactors 1,2 require no helper.

For q>K^η with a sufficiently small fixed η>0, run the [arithmetic large sieve used for fixed m](https://github.com/eliottcassidy2000/math/blob/6110e9b2489a850b74ca9657ab48874b7ba33554/research/erdos_straus_full_prefix_all_numerators_subgroup_sieve_20261214.md), in the progression parameter modulo m and up to sieve primes ℓ≤z=K^η. Omit primes dividing 2ms. Every sieve prime forbids one class of the parameter by q≠0; those with ℓ≡−1 mod s forbid the second, distinct class sq+1≠0. Choose large-sieve cutoff K^(1/4). Its numerator is O(X/m) uniformly, since X/m≥K/m and m is polyloglogarithmic. The denominator dominates a fixed fraction of the corresponding Euler product: expand over squarefree choices, and the random log-size of the chosen product has expectation O(log z) with an absolute constant (at most two forbidden classes). Markov's inequality puts at least half its weight below the cutoff for fixed small η. Ordinary Mertens and the extra helper factors give an incompatible upper bound
```
O( (X/(m log K)) · product_(ℓ|2ms)(1−1/ℓ)^(-1)
    · exp(−sum_(ℓ≤z, ℓ≡−1 mod s, ℓ∤2ms) 1/ℓ) ).
```

For clarity, a uniform lower helper sum follows by applying the [classical Siegel–Walfisz theorem, as stated in Chapman–Chow](https://wrap.warwick.ac.uk/id/eprint/195534/1/arithmetic-ramsey-theory-over-the-primes.pdf#page=6), on t≥exp(s²), then partial summation. It gives at least (U−O(1+log s))/φ(s)−O(1). Removing primes dividing 2ms costs O(log(2ms)); this crude bound and product_(ℓ|2ms)(1−1/ℓ)^(-1)≤2ms suffice. Since U/s≥(log U)^2 for s≤S, the incompatible bound divided by X/(φ(m) log K) is exp(−(log U)^2+O(log U)), uniformly tending to zero. The negligible q≤K^η cut may be added back. Siegel–Walfisz also counts prime candidates uniformly over these moduli: each candidate progression contributes (1+o(1)) X/(φ(m)log K).

## The omitted cofactors have negligible harmonic mass

For m≤S the preceding covers every cofactor. For S<m≤U^(1+ε(K)), put F_m(t)=sum_(s≤t,(s,m)=1)1/s. Möbius inversion and the harmonic expansion give, at t=S and t=m,
```
F_m(t) = (φ(m)/m) [log t + γ + sum_(p|m) log p/(p−1)]
         + O(τ(m) log(2m)/t).
```
For each divisor d≤t use H_floor(t/d)=log(t/d)+γ+O(d/t); adding d>t to the formal main term costs at most O(log(2m)/t) per divisor. The error is o(1) uniformly because t≥S and τ(m)=m^o(1). Also F_m(m) is bounded below by a positive constant (it includes 1), and the positive displayed main term dominates (φ(m)/m)log m asymptotically. Thus the relative harmonic loss is bounded by log(m/S)/log m+o(1)=o(1). For an upper bound on the omitted cofactor rows just count every prime candidate, again uniformly by Siegel–Walfisz.

Finally the [cubic terminal cutoff](https://github.com/eliottcassidy2000/math/blob/97a072c14d046b251e91e0929b518bd4eac8a0b4/research/erdos_straus_full_prefix_all_numerators_cubic_cutoff_lucas_20261214.md) leaves O(m²) small rows and only the numerator-five square lane beyond the cutoff; even O(sqrt K) square rows is negligible. Distinct large prime letters represent different rows, since a modulus sq with q>m and s<m has a unique such prime. Summing the uniform progression counts proves the claimed formula.
