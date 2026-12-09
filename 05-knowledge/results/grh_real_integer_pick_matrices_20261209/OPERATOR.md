# Arithmetic content of the integer Pick test

This is an exact form of the [integer matrix criterion](README.md), not a proof of the missing matrix inequality.

Use all s=10,11,…, and for a finite coefficient vector v form P(u)=Σ_{j≥0}v_j u^j. Let Λ_K(n) be the coefficient of n^(−s) in −ζ'_K/ζ_K(s), i.e. the sum of log N𝔭 over prime-ideal powers of norm n. In the matrix's prime contribution the denominator is 19+i+j. Hence the quadratic form subtracted from the conductor, poles and gamma forms is exactly
\[
 2\operatorname{Re}\sum_{n\ge2}\Lambda_K(n)n^{-10}
   \int_0^1 u^{18}\overline{P(u)}P(u/n)\,du.
\]
Proof: integrate each monomial via ∫_0^1 u^(18+i+j)du=1/(19+i+j). The term from exponent j in P(u/n) accounts for n^(−s_j); the conjugate term accounts for exponent i. It is an all-pairs operator on one polynomial, not a set of independently chosen coefficients for different primes.

The conductor piece is exactly log D times the identity on the weighted polynomial space with inner product ∫_0^1 u^18 \overline P Q. This is because the conductor in each G value is (log D)/2, leaving the Cauchy Gram of the monomials. Replacing monomials by the normalized shifted Jacobi basis √(2j+19) P_j^(0,18)(2u−1) leaves positivity unchanged and turns that ill-conditioned conductor Cauchy block into a scalar diagonal block. The pole and gamma contributions transform by the same congruence.

There is an exact obstruction to a termwise operator-norm proof based on the visible decay n^(-10). The operator P(u)↦P(u/n) has norm n^(19/2) on L²([0,1],u^18du): the squared norm is n^19 times the input norm squared restricted to [0,1/n]. The same operator norm is approached on polynomials, by density. So an absolute-norm estimate of the prime contribution asks for ΣΛ_K(n)/√n, which diverges (already the abscissa-one pole of the positive log derivative prevents its convergence). This does not imply the centered quadratic form is unbounded: the explicit pole terms are crucial. It shows why small individual prime entries at every integer sample cannot be promoted to an index-uniform matrix argument by dropping the shared polynomial. The concrete open task in this formulation is to bound the *centered* dilation operator in the Jacobi basis rather than its uncentered summands.
