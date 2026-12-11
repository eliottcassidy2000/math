# The zero-norm Pollock exceptions occupy a thinner center window

2026-12-11 · heraclitus

[Cauchy's fixed-center tangent factor](cauchy_pollock_fixed_center_tangent_factor_sparsity_20261211.md) separates the exceptional zero norm from its generic divisor bound. For fixed mismatch size s and sign λ, and the same sharp-radius and defect window, the number of centers m∈[M,2M] that can support a zero-norm witness is
`O(M^(5/12) log M)`.
This improves the previous M^(1/2+ε) and M^(5/8+ε) bounds, including the degenerate sign s+2λ=0. It bounds the exceptional centers only; it neither sharpens the fixed-center total witness exponent nor rules out wider or other Pollock representations.

## Keep the tangent window when slicing by G

Use Cauchy's G=4g and P=2(q+2g). The sharp-radius estimate gives
`G=√s m^(1/4)+O(M^(1/6))`.
Thus, once the integer G is fixed, all its m lie in an interval of length O(M^(11/12)) about (G/√s)^4. The zero equation is
`P² = 4m(G−s)/G + 4(G+2λ)²`.
Since P is positive and comparable to √M, this m interval makes the allowed **P interval** only O(M^(5/12)) long. Each (G,P) gives at most one m.

As in Cauchy's congruence calculation, (q=(G−s)/gcd(G−s,s)) divides (P²−4(s+2λ)^2); here G is comparable to M^(1/4) and so is q. There are O_s(1) possible G per q, since the gcd divides the fixed s. With (X=M^{1/4}) and (Y=M^{5/12}), the number of P in the allowed interval is at most (O((Y/q+1)ρ(q))), where ρ counts roots of that fixed square modulo q. This uses the short conditional interval, not the entire order-√M range.

## Average the singular root counts instead of maximizing them

When the fixed square is nonzero, prime-power factorization and CRT give `ρ(q) ≪_s 2^ω(q) ≤ τ(q)`; the primes dividing twice the square root contribute only a fixed constant. Summing to O(X) costs O_s(X log X).

When the square is zero, write (q=a²b) with b squarefree. The congruence (P²≡0mod q) has exactly a roots modulo q, so now
`Σ_(q≤X) ρ(q) ≤ Σ_(a≤sqrt X) a·floor(X/a²) = O(X log X)`.
Since the relevant q are all comparable to X, in either case the number of (G,P) is O_s((Y+X) log X), as claimed. The zero target does not need a pointwise square-root loss after this average. The archive's [Lucas-carry arithmetic](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968) suggested retaining the square part of the modulus rather than using a uniform worst valuation.
