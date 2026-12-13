# A growing but very narrow Erdős–Straus shift bank for both solution types

The [half-group ratio test](https://github.com/eliottcassidy2000/math/commit/3c226a51717d113d1a66873e5442396d270348c0) can be run uniformly in a growing bank. Let L=log log X. For some absolute c,ε>0, all but
    O(X exp(−c L²/log L))
primes p≤X with p≡1 mod4 have both Type I and Type II Erdős–Straus solutions at one shared denominator x=(p+q)/4, where q≤εL is prime and q≡3 mod4. Thus the interval above p/4 has length O(log log X). This is a narrow-window existence result for almost all primes, not an estimate on the strongest known unrestricted exceptional set.

## Uniform moving sieve

Take ε=1/10 and let Q be the indicated bank, of size m~εL/(2 log L) by the prime number theorem in the class 3 mod4. If all shifts fail the ratio certificate, assign to each q exactly half its unit classes omitted by the prime factors of x. There are at most
    ∏_{q∈Q} 2^q ≤ exp((log 2) ε m L)
assignments. For one fixed assignment, sieve p candidates by primes ℓ between T=exp(L²) and z=X^(1/(10R)), with R the next even integer after 20(m+1)L. Discard p≤z before taking the union. Observe T<z for large X and ignores all shift collisions. Each prime ℓ forbids ν_ℓ≤m+1 distinct residues, namely 0 and each −q for which ℓ belongs to q's omitted classes.

Put μ=Σ_(T<ℓ≤z)ν_ℓ/ℓ. Uniformly for q≤εL, the [Siegel–Walfisz prime theorem](https://terrytao.wordpress.com/2009/09/24/the-prime-number-theorem-in-arithmetic-progressions-and-dueling-conspiracies/) and partial summation give, summed over any fixed half of the units for that q,
    Σ_(T<ℓ≤z, ℓ mod q omitted) 1/ℓ
      = (1/2)(log log z−log log T)+o(1).
In fact use the theorem throughout t≥T, where q≤log t; the summed integrated error over at most q classes is O(q exp(−c₀ sqrt(log T)) poly(log T)), negligible. Since log log z=L−O(log L) and log log T=2 log L, this gives μ≥0.4mL for large X. Ordinary Mertens gives μ≤2(m+1)L.

Apply even-order Bonferroni through degree R. For each j-prime intersection, CRT replaces its count by X times the product of ν_ℓ/ℓ with error at most (m+1)^j. All such errors add to at most
    Σ_(j≤R) [z(m+1)]^j = X^(1/10+o(1)).
In the independent model the even truncation is at most the no-hit probability plus the next unsigned term, i.e.
    exp(−μ) + μ^(R+1)/(R+1)! ≤ exp(−0.4mL)+exp(−R).
The last inequality holds by the choice of R and the bound on μ. Multiply by the number of omitted-class assignments; (log 2)ε<0.4, hence the surviving bound is O(X exp(−c₁ mL)). Low primes p≤z and CRT errors are negligible. The value of m gives the claim.

The role of the narrower window is literal: the above argument wins at a shift whose own factor-ratio graph reaches both signs. It is not obtained by first finding an arbitrary Egyptian-fraction solution and then estimating its denominators.
