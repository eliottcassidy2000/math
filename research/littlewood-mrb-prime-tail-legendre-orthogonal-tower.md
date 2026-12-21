# The prime-tail Pythagorean pair is the first Legendre block

The [MRB signed-prime tail calculation](https://github.com/eliottcassidy2000/math/blob/c2dca8c866ff1f14ba67f216ea28e059bd51daee/research/mrb-prime-phase-real-intervals-two-scale-gaussian.md) identifies the first two centered scores of the nonlinear complex twist with normalized p⁻¹ and p⁻² sums using the same signs. Their correlation is √3/2 and the second residual has standard deviation 1/2. The underlying prime bank has a complete orthogonal dictionary: it is the shifted Legendre basis, with uniform measure on reciprocally scaled primes. This extends the abstract Pythagorean split without claiming that the original complex MRB observable contains all the higher scores.

Let ε_p be independent fair signs, and define the polynomial read
    Z_P(f)=sqrt(P log P) Σ_(p>P) (ε_p/p) f(P/p).
The sum exists in L². For any fixed finite list of real polynomials, the vector of these reads converges to a centered Gaussian vector with covariance
    Cov(Z(f),Z(g)) = ∫₀¹ f(u)g(u) du.
Indeed, partial summation of the prime number theorem gives Σ_(p>P) p^(−s) ~ P^(1−s)/((s−1)log P) for fixed s>1. Hence for the monomials u^i,u^j, the covariance tends to 1/(i+j+1). Linearity handles polynomials. Each individual prime coefficient in any fixed linear combination is O_f(sqrt(log P/P)), and the variance has a finite limit. Thus the triangular-array Lindeberg condition holds (or multiply the sign characteristic functions and use log cos x=−x²/2+O(x⁴)). For the infinite row sums, the same uniform coefficient bound controls the total fourth-power error by max coefficient² times row variance.

Apply this to h_r(u)=sqrt(2r−1)u^(r−1). The normalized raw r-th score has correlation with the s-th score
    sqrt((2r−1)(2s−1))/(r+s−1).
In particular r=1,2 gives √3/2. Write L_j(u)=sqrt(2j+1) P_j(2u−1), with P_j the ordinary Legendre polynomial normalized by P_j(1)=1. The L_j's are orthonormal on [0,1]; thus the reads Z_P(L_j) converge in any fixed finite bank to independent standard normals. The leading coefficient of P_j(2u−1) is binom(2j,j) (by Rodrigues's formula). Therefore the r-th raw score, after projection onto all the previous scores, has residual exactly
    binom(2r−2,r−1)^(−1) Z(L_(r−1)).
For r=2,3,4,5 the residual standard deviations are respectively **1/2, 1/6, 1/20, 1/70**. Their squared values are the exact variance budget of the final orthogonal leg, and the remainder of the original unit variance lies in previously read legs.

There is a canonical finite-P version: orthonormalize polynomials for the discrete positive measure
    (P log P) Σ_(p>P) p^−2 δ_(P/p).
Each fixed Gram matrix converges to the corresponding Hilbert matrix, which is positive definite, so its orthonormalization converges coefficientwise to the shifted Legendre basis (with positive leading terms). The adjusted reads have exactly identity covariance at each P, though they are not independent before the Gaussian limit. This is the distinction emphasized by [Long's Gaussian homogenization comparison](https://hexagonmath.org/2612.05537): keeping or discarding phase labels is different from reproducing a covariance matrix.

The shape dictionary also identifies the limit for any fixed continuous reads f: polynomial approximation in the sup norm gives an L² approximation uniform for large P, since the total discrete mass tends to one. The covariance carrier is the Lebesgue interval, not a new cyclotomic or modular invariant. Only the first two raw channels have been identified with the actual centered nonlinear MRB twist in the linked theorem. Higher channels here are additional named probes of the same prime sign bank.
