# Missing rectangular hyperbola blocks: exact Schur-Ferrers boundary determinant

23 Dec 2026. Extends [Gauss's sharp single-site conditional stencil](https://github.com/eliottcassidy2000/math/commit/9eeaf202a4330e3d8958183fb9a0336e6e5f20ec) to arbitrary finite holes and solves the full-volume Schur determinant on boxes. Work on the same limiting lattice, not finite-modulus Collatz.

Let D=product_i(1-rho_i T_i)^d, rho_i=1/ell_i, DY=Z with centered independent innovations variance sigma², invertible absolutely summable filter. Q=D*D has precision coefficients supported exactly [-d,d]^k. For a finite missing set S, write B=(S+[-d,d]^k)\S. Then the optimal **joint linear predictor** of Y_S from the entire observed complement is -Q_SS^{-1}Q_SB Y_B, with exact residual covariance sigma² Q_SS^{-1}. The minimum number of observed sites for this joint risk is exactly |B|. Proof: the row vector (QY)_S has zero covariance with all exterior Y and covariance sigma² Q_SS with itself. The principal Q block is positive definite since the infinite precision symbol is bounded below. Every boundary column Q_SB is nonzero by support, and multiplying by an invertible matrix cannot annihilate a nonzero column. The covariance of the observed field is bounded below, so omitting a nonzero column strictly raises some linear risk. No Gaussian inference is required.

If Z has density f, the conditional density of the entire finite missing block is proportional to product_{u in A} f((D y)_u), with A the set of innovations affected by S. This is the one-sided Minkowski expansion of S by the reflected [0,d]^k stencil (orientation depends on the shift convention); |A|=product_i(N_i+d) for a rectangular S. Only exterior points in B appear in these factors. The proof is the same finite linear quotient as the single-site result: the kernel of the outside-read map among affected innovations is the injective subspace D applied to arrays supported on S. Conditioning on the linear quotient and changing variables gives the joint conditional density. In general this is non-Gaussian. The linear covariance formula above is an unconditional linear error covariance, not a claimed conditional covariance of that density.

## Exact determinant for a rectangular missing set

Let S=product_i[0,N_i-1], V=product_i N_i. The necessary boundary has
    |B|=product_i(N_i+2d)-V
sites, including all corners, but the uncertainty determinant factorizes. Define one-dimensional precision Gram M_N(rho)=T_N(|1-rho z|^{2d}); its entries are the finite-lag autocorrelations of the order-d filter. Then Q_SS=Kronecker_i M_{N_i}(rho_i). Hence

    det Cov_linear_error = sigma^(2V) product_i det(M_{N_i}(rho_i))^(-V/N_i).

Here the elementary Ferrers sum is exact:

    det M_N(rho) = sum_{lambda_1<=N, length(lambda)<=d}
              rho^(2|lambda|) s_lambda(1^d)^2,
    s_lambda(1^d)=product_{i<j<=d} (lambda_i-lambda_j+j-i)/(j-i),

padding lambda with zeros. So the precision determinant is the squared Schur histogram of a literal d-by-N Young box.

Proof: let C be the (N+d)-by-N convolution matrix with entry (-rho)^(r-j) binom(d,r-j), zero outside 0<=r-j<=d. C^T C=M_N. Each choice of N rows has a unique partition mu_i=r_(N+1-i)-(N-i) after ascending indexing rows r_1,...,r_N starting at 0. It has at most N parts and width <=d. Reversing both row and column order gives the elementary-symmetric determinant det[e_(mu_i-i+j)(1^d)], after extracting the sign/power (-rho)^|mu|. By the dual Jacobi-Trudi identity this is s_(mu')(1^d). The conjugate lambda=mu' has at most d parts and width <=N. Cauchy-Binet sums exactly the squares of these minors. The product formula displayed is the Schur alternant at equal variables (cancel Vandermonde factors in the coalescing limit).

N=1 recovers Gauss's B_d(rho²). For d=1 the formula is the finite geometric sum. Exact integer replay for d=1..4, N=1..10, ell=3,5,7: 120 determinants and 13,056 partition evaluations. Compare det of the integer convolution Gram (scale rho denominator ell^d) against sum of integer dimensions squared times ell^(2(dN-|lambda|)); all equal by Bareiss.

## All-depth charge and sharp finite correction

Write t=rho². The infinite sum by the ordinary Schur Cauchy identity (both alphabets consist of d copies of rho) is (1-t)^(-d²). The missing tail has the sharp asymptotic

    (1-t)^(-d²) - det M_N(rho)
      ~ N^(2d-2) t^(N+1) /
          [(d-1)!² (1-t)^((d-1)²+1)].

To prove this, write lambda=(N+1+j,mu), where j>=0, length(mu)<=d-1, mu_1<=N+1+j. The dimension formula splits into s_mu(1^(d-1)) times product_{i=1}^{d-1}(N+1+j-mu_i+i)/i. For fixed (j,mu), divide the squared product by N^(2d-2); it tends to 1/(d-1)!². The normalized product is bounded above by C_d (1+j+d)^(2d-2) uniformly N>=1; the weighted double sum is dominated by this polynomial times t^j s_mu(1^(d-1))² t^|mu|. It is summable by Cauchy and a geometric series, so dominated convergence yields the constant, with the empty partition convention at d=1. This proves both exponent and leading coefficient.

Consequently the log uncertainty determinant, normalized to its independent-innovation volume sigma^(2V), has boundary charge

    log(det Cov_linear_error / sigma^(2V))
      = d² sum_i (V/N_i) log(1-rho_i²)
        + sum_i (V/N_i) O(N_i^(2d-2) rho_i^(2N_i)).

Thus corner reads are indispensable for exact reconstruction but contribute *no independent corner term* to the asymptotic log determinant: rectangular tensor gluing is a pure codimension-one charge with an exponentially small finite correction. This is a precise version of the old perimeter-versus-area question. For rank2, two rails, square side N, the exact boundary budget is 8N+16 (N=1 gives 24); the non-Gaussian density has (N+2)^2 affected innovation factors. Neither count is being equated to a Platonic symmetry group.

## Archive bridges
- [Delayed Schur signed phase rectangle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-schur-signed-phase-rectangle.md): corner reserve is finite; here a Young diagram at the boundary labels every nonzero minor and the Schur square weights charge exact transport.
- [Binary sign kernel common frame](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-sign-kernel-common-frame-rank.md): after matching the shared register, a nonzero named column cannot disappear under invertible interior transformation.
- [Beta moment threshold fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md): the omitted positive Schur tail has a sharp polynomial-times-geometric law, not cancellation by rounding.

This result belongs to the limiting hyperbola filter, not to actual prime-gap or Collatz descent.
