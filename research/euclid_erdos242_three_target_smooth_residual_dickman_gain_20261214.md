# Smooth residuals improve the localized three-target Erdős–Straus sieve

Extend [Euler's three legal divisor targets](https://github.com/eliottcassidy2000/abstract-structures/commit/60485299b7c0749f3a6bb286ad95bcd56c323b81) and [Shannon's short-window CRT sieve](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f). Put C=(1/4)∏_{ℓ odd prime}(1+1/(ℓ(ℓ−1))), and let ρ be the Dickman function (1 on [0,1]). For fixed A>0 the exceptional bound in [X,2X], with smallest denominator 0<4x−p≤(log X)^A, is

    O_{A,η}(X exp(−η(log log X)^2))
    for every η < C [ A + 2 ∫_0^A ρ(u) du ].

Within the single-prime-factor three-target witness, this is strictly stronger than the preceding constant C(A+2 min(A,1)) when A>1; for example at A=2 the new threshold is C(8−4 log 2), rather than 4C. For A≤1 it recovers the same threshold. The concurrent [square-divisor sieve](https://github.com/eliottcassidy2000/abstract-structures/commit/af2235eee01e5fbf07ce89a79aca7661a6dbf23c) is stronger overall but uses a different, richer witness. The result here isolates the improvement available from smooth residuals without the added divisor; it is not an all-prime result.

## Condition on the prime factors of the residual, not its length

Write L=log log X, M=(log X)^A, B=log X/L². Call m smooth if P⁺(m)≤B. Instead of enabling the extra two targets only for small m, enable them for *all smooth* m≤M with m≡3 mod 4. Use the single target −1 for all permitted residuals, including the nonsmooth ones. All the smooth residuals divide

    T = ∏_{3≤ℓ≤min(B,M), ℓ prime} ℓ^floor(log M/log ℓ),

and log T ≤ B log M=O_A(log X/L), so T=X^o(1). Split into residue cells p≡r mod T with p≡1 mod 4. The small-residual CRT proof applies exactly as before, because every newly activated target is constant within its cell. In a coprime cell the three tests for a smooth residual are q≡−1,−r,−r^−1 mod m. Merging coincident tests loses weight at most 2Σ_{m|r−1}1/φ(m)+Σ_{m|r²−1}1/φ(m), with both sums now restricted to smooth m≤M, m≡3 mod4.

For completeness the old bad-cell bound still applies although the powers inside T are deeper. Each sum is bounded by a product of factors 1+Σ_{j≥1}1/φ(ℓ^j) over ℓ≤B dividing r^i−1 (i=1 or 2). For primes ℓ≤L² the factor is O(log L) uniformly. Above L², each indicator has probability ≤2/ℓ, with independence across distinct ℓ under uniform r modulo T. The exponential moment of L² times the sum of reciprocals of those larger primes is O(1). Thus either divisor sum exceeding δL has probability exp(−Ω_δ(L² log L)). Quote the bound over all cells before restricting to coprime ones, so no hidden normalization is needed.

## Harmonic mass of the smooth residuals

Let H_B(V)=Σ_{n≤V,P⁺(n)≤B}1/n. By partial summation, or by substituting t=B^u in the counting integral, the fixed-u [Dickman asymptotic](https://math.dartmouth.edu/~carlp/smoothfinal.pdf#page=1) and dominated convergence give H_B(M)/log B → ∫_0^A ρ(u)du, since log M/log B→A. The same limit holds if M is divided by any fixed integer. The odd part is H_B(V)−(1/2)H_B(V/2), so half that main term.

To separate the two odd classes modulo 4, use the nontrivial character χ₄. Its truncated harmonic sums over all integers are bounded. Include-exclude the primes >B in the smooth restriction: the twisted harmonic sum over smooth n≤M is bounded by a constant times Σ_d 1/d over squarefree d≤M with all prime factors >B. Such d use at most floor(log M/log B) factors and Σ_{B<q≤M}1/q=O_A(1), so the twisted sum is O_A(1), uniformly for any cutoff ≤M. Thus either residue class modulo 4 has a quarter of the untwisted smooth harmonic main term. The argument also works with either target class for the quotient m/d below.

Finally convolve 1/φ(m)=m^−1 Σ_{d|m} μ(d)^2/φ(d). For a fixed odd d eventually d is smooth, and m/d runs over smooth integers in one odd class. Its harmonic main term has unchanged normalized limit; the coefficients μ(d)^2/(dφ(d)) are absolutely summable, so a bounded-tail argument gives

    Σ_{m≤M, m≡3 mod4, P⁺(m)≤B} 1/φ(m)
      = (C ∫_0^A ρ(u)du + o(1)) L.

## Feed the additional harmonic mass into the same sieve

For large auxiliary primes q∈(exp((log X)^ε), exp(log X/L³)], all forbidden roots −m mod q from distinct residuals are distinct, even when their target labels differ. Uniform Siegel–Walfisz at each m≤M sums the auxiliary prime reciprocals in the required classes; no prime distribution in the large cell modulus T is invoked. In good cells, the sieve expectation is at least

    ((1−ε) C [ A + 2 ∫_0^A ρ(u)du ] − O(δ) + o(1)) L².

Truncate upper Bonferroni at a sufficiently large even multiple of L² as in the baseline. Per-cell CRT remainder sums are X^o(1), and multiplying by T=X^o(1) preserves that bound; summing the main terms costs only X. The bad cells contribute a smaller order by the exponential moment bound above. Let ε and δ be sufficiently small fixed constants for the requested strict η. For p≡3 mod4 the residual 1 handles the row as in the baseline. The proof spends no arithmetic distribution of the original primes p across the large cells and gives no deterministic good row for each prime.
