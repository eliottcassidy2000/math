# An actual 1/N correction for neutral weighted founder blowups

There is a model in which the high-degree tail can be controlled by the block-constant modes: replace each founder vertex by b sites with **neutral weight 1 within each fiber** in the mean-normalized path product, not by a realized regular tournament. Between fibers i,j use weight 1+zA_ij. This gives the weighted blowup of the nine-site pair, with no internal skew block. For this model the entire candidate in the [formal-correction computation](https://github.com/eliottcassidy2000/math/commit/5c7a61d1ad36a69db988121735fb8520bc9b8498) is the actual relative 1/N term at z=1. The distinction from the requested family of regular tournament fibers is essential.

## Exact Markov representation

Fix an n-site regular founder A. Let P_z=(11ᵀ+zA)/n and consider length-N=n b words of physical colors in [n]. A word with each color used b times has exactly (b!)^n lifts to permutations of the blown-up sites. Start the color chain uniformly and use P_z as transition matrix. For z∈[0,1] this is a Markov chain and the length-N path normalizing polynomial is **exactly**
```
F_A,b(z) = Pr_z(each color count equals b) / Pr_0(each color count equals b).
```
This follows by multiplying the transition factors along the word. The identity extends algebraically to complex z; the numerator there is the same Fourier coefficient, not a probability claim.

## Uniform saddle near the real interval

Suppress the last count coordinate, put its Fourier angle zero, and use the twisted matrix P_z diag(exp(iθ)). For real z∈[0,1], P_z is irreducible with positive diagonal. The twisted matrix has spectral radius strictly below one off θ=0 on the reduced torus: equality in the eigenvector triangle inequality propagates constant modulus by irreducibility, and the positive diagonal then forces every exp(iθ_j) equal to the same eigenvalue. The last is one. The founder is fixed, so compactness gives a uniform spectral gap outside any fixed neighborhood of zero. It persists in a small complex neighborhood of [0,1]. At zero the simple eigenvalue one and its spectral projection vary analytically, with all other eigenvalues uniformly inside the unit disk.

The centered logarithm of the leading eigenvalue has quadratic part −θᵀΣ_zθ/2. On contrasts, the natural covariance operator is
```
Σ_z = (1/n) (I+K²)(I−K²)⁻¹,    K=zA/n.
```
For real z this follows by summing stationary covariances: the lag-k covariance on contrasts is n⁻¹ K^k, and adding the transpose cancels odd lags. The reduced-coordinate covariance differs by a common choice of coordinate basis. Positive definiteness for real z follows from ||A/n||<1 (for skew signs, the largest singular value occurs twice and its square is at most n(n−1)/2); analyticity preserves a uniformly positive real quadratic form on a sufficiently narrow complex tube. In particular cospectral founders have identical reduced covariance determinants on that tube.

For clarity, in Fourier inversion split at ||θ||=N^(−2/5) and at a small fixed radius. Off the small fixed radius the uniform spectral gap is exponential (bounded matrices of fixed dimension give uniform exponential bounds on powers by a resolvent contour). Between the two radii the centered leading eigenvalue has modulus bounded by exp(−c||θ||²). Inside the shrinking ball put s=√N θ. Analytic Taylor expansion of the leading eigenvalue and its amplitude gives the Gaussian term plus an order-N^(-1/2) odd polynomial, which integrates to zero on the symmetric ball. The remaining error is O(1/N) relative to N^(-(n−1)/2), uniformly on the complex tube: expand the cubic exponential once, bound its square and the fourth-order remainder by a fixed polynomial in s times a Gaussian. The initial and terminal vectors only change the analytic amplitude, whose value at zero is one. The iid denominator has the identical estimate. Hence
```
F_A,b(z)=D_A(z)+O(1/N)
```
uniformly there, with D_A the leading covariance determinant ratio.

## Summing every coefficient for the weighted model

For cospectral A,A' the leading terms D are identical, so N(F_A',b−F_A,b) is locally bounded on that complex tube. The [fixed-degree partition expansion](https://github.com/eliottcassidy2000/each-problem/commit/e9bc0cf4c62a61bc44194bc677b478e51f03109c) applies unchanged to the weighted skew matrices: it uses bounded entries, skew symmetry and vanishing row sums; it does not require all off-diagonal skew entries to be signs. The [core resolvents](https://github.com/eliottcassidy2000/math/commit/f7b8fd357d25524441ee18eb9766635e879896f5) and neutral-fiber scaling show that these fixed Taylor coefficients converge to those of D(z)ΔC₁(z). By normal-family compactness and the identity theorem every subsequential limit on the connected tube is this same analytic function. In particular at z=1,
```
F_A',b(1)/F_A,b(1) = 1 + ΔC₁(1)/N + o(1/N).
```
For the nine-site reversal the constant is approximately −0.013938156887. This argument controls the weighted evaluation; it does not claim an absolute tail bound for raw Taylor coefficients on a circle. Nor can the Markov representation simply replace actual regular fibers: their Hamilton-path weights depend on the named within-fiber order, not only on the color transition. The next problem is controlling that extra register at scale o(1/N).
