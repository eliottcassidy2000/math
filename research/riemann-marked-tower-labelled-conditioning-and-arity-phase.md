# The labeled two-step tower law at fixed n retains an arity phase

For uniform set partitions of exactly n labeled leaves, put R e^R=n and let b be the decreasing real root of R^b/Gamma(b+1)=1. Write f=b−floor(b). The height-two event of the [one-level marked tower](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md) has probability

    (R/n) [L(f)+o(1)],
    L(f)=Σ_(j in Z) exp(2(f−j)) exp(−exp(f−j)).

Given height two, the first arity minus floor(b) has total-variation distance o(1) from the normalized summands in this series. Here b=eR−(1/2)log(2π eR)+o(1). This transfers [Euler's independent-Poisson calculation](https://github.com/eliottcassidy2000/math/blob/f08adf9271d0cdd8524051ed2906e8ae70703373/research/marked-permutation-towers-labelled-partition-exact-formula.md) to the fixed-size labeled ensemble, not the uniform integer-partition ensemble.

## The local probability ratio

Let C_j be independent Poisson with means μ_j=R^j/j!, and let S=Σ j C_j. Conditioning on S=n gives the uniform labeled set partition. Set σ²=Var(S)=n(R+1). For event C_1=a and C_a=1, a>=2, the remaining weighted size S_a deletes indices 1,a and must equal n−2a. The conditioning multiplies the preconditioned mass by Pr(S_a=n−2a)/Pr(S=n).

Near the decreasing crossing (a=b+O(1)), μ_a is bounded, so the omitted mean and the difference between the target and remaining mean are O(R), and the omitted variance is O(R²). The ratio above is 1+o(1) uniformly on every bounded crossing window. For all a>=2 the ratio is bounded by a common absolute constant. Here are Fourier estimates proving both claims.

For a sum retaining a set J of indices, the absolute characteristic function is exp(−Σ_(j in J) μ_j(1−cos(jθ))). On |θ|<=1/(10R), retain just the j in [R−sqrt R,R+sqrt R] other than the deleted ones; these contribute a constant fraction of σ², by Stirling uniformly on this interval. Thus the magnitude is bounded by exp(−cσ²θ²). Outside that θ interval and within [−π,π], choose two consecutive indices from the four consecutive integers starting at floor R which are not deleted (at most one of these is deleted, for large R). At least one of their phases has distance >=1/(30R) from 2πZ: otherwise their difference forces |θ|<1/(15R). Both means are ≍e^R/sqrt R. The resulting bound exp(−c e^R/R^(5/2)) is negligible even on the full outer interval. These bounds give a uniform O(1/σ) point probability by Fourier inversion.

For S and for S_a with a=b+O(1), center the characteristic function and set θ=t/σ. Its log converges to −t²/2 at fixed t since Σ j³μ_j=O(nR²)=o(σ³); the target shift from the mean is o(σ). The same Fourier bounds allow dominated convergence, giving each point probability (1+o(1))/(sqrt(2π)σ) and proving the stated ratios.

## Recover the phase

The unconditioned arity mass is exp(−R) μ_a² exp(−μ_a). As in Euler's proof, the sum of μ_a² exp(−μ_a) outside |a−b|<=K tends uniformly to zero as K tends to infinity: below 2R the means are large, and above 2R they decrease geometrically with ratio at most 1/2. The global point probability bound preserves this truncation after conditioning. On bounded windows Stirling gives the expansion for b, and the consecutive ratio μ_(a+1)/μ_a→1/e, so μ_(floor(b)+j)=exp(f−j)+o(1) for bounded j, uniformly in f. This gives the claimed series and the total-variation conclusion. L is positive, bounded, continuous and 1-periodic; truncation justifies all these statements. No claim about towers outside this marked model is needed.
