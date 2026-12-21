# The growing Legendre bank has an exact log-squared threshold

Extend the [whitening and radial separation result](https://github.com/eliottcassidy2000/math/blob/fcb7db7f01506d3935dff0d15c4190e39a8c3ba6/research/gauss-mrb-growing-vector-false-standard-gaussian-and-whitening.md). Let L=log P and r/L^2 tend to lambda in [0,infinity), with r tending to infinity. In the unwhitened linear prime-sign Legendre vector Z of [Hardy's window](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/hardy-mrb-growing-legendre-prime-tail-window.md), the exact Euclidean quadratic transport limit is
    W2(Law(Z), N(0,I_r)) -> (sqrt(lambda)/2) sqrt(4(log 2)^2 + pi^2/3).
The mechanism is the arcsine square moment of the forgotten logarithmic weight, not a non-Gaussian fluctuation. This does not assert convergence in total variation for the whitened bank or additional axes in the nonlinear MRB twist.

## Compress the missing log weight

Write Pi_r for the Lebesgue orthogonal projection onto polynomials of degree <r on [0,1], and nu for arcsine measure du/(pi sqrt(u(1-u))). The shifted Legendre Jacobi recurrence has diagonal 1/2 and limiting off-diagonal 1/4. Thus the measures K_r(u,u)du/r, K_r the Legendre reproducing kernel, tend weakly to nu. For an elementary check, first use a monomial: diagonal entries of its recurrence matrix power tend to the return-walk moment of the limiting bilateral tridiagonal matrix, with Fourier symbol (1+cos(theta))/2. Cesaro and then polynomial approximation give weak convergence. [The Legendre Bernstein bound](https://dlmf.nist.gov/18.14) gives K_r(u,u)/r <= C/sqrt(u(1-u)), uniformly (include the constant term separately).

For any real f in L2(nu),
    (1/r) ||Pi_r f Pi_r||_HS^2 -> integral f^2 dnu,
where the middle f denotes multiplication. For polynomial f, the loss from replacing the squared compression by Pi_r f^2 Pi_r is a boundary spill of fixed rank and bounded norm, because multiplication has finite bandwidth. The trace of the latter tends to the arcsine integral. For general f approximate by polynomials in L2(nu) and use ||Pi_r (f-q) Pi_r||_HS^2 <= integral |f-q|^2 K_r(u,u)du; Bernstein controls this uniformly. All uses of the unbounded log are therefore in a weighted L2 norm.

Here S_0=Pi_r w Pi_r with w=L/(L-log u). Setting f=log u gives L(w-1)=f/(1-f/L), differing from f in absolute value by at most f^2/L. Since log^4 u is nu-integrable, this yields
    L^2 ||S_0-I||_HS^2/r -> integral log^2 u dnu
                         = 4(log 2)^2 + pi^2/3.
The last identity follows by differentiating the beta integral B(1/2+s,1/2)/B(1/2,1/2) twice at zero. The same domination gives L tr(S_0-I)/r -> integral log u dnu=-2 log 2. Hardy's operator-error estimate gives ||S-S_0||op<=12r^2 eta(P) for the true covariance S. Its HS error is o(sqrt(r)/L) in the logarithmic window. Also ||S-I||op=o(1), by that estimate and the bound on 1-w from the previous note.

## From covariances to the actual vector

The same-covariance Wasserstein-1 estimate from the earlier note is O(r (log P/P)^(1/6)) between Z and N(0,S), with no continuum covariance error in this comparison. Both laws have Euclidean norm fourth moment O(r^2) (for the sign sum by the fourth-moment expansion, for the normal directly). In a coupling realizing the Wasserstein-1 estimate up to a factor two, Holder interpolates E||X-Y||^2 <= (E||X-Y||)^(2/3) (E||X-Y||^4)^(1/3). For r=O(L^2) this proves the Wasserstein-2 distance to N(0,S) tends to zero.

For the normal pair the squared optimal distance is exactly sum_(j<r)(sqrt(lambda_j(S))-1)^2, by diagonalization, scalar Cauchy-Schwarz for every matched coordinate, and equality using the same standard normal coordinates. Since all eigenvalues tend uniformly to 1, this equals (1/4+o(1))||S-I||_HS^2. The triangle inequality gives the stated limit for the original sign vector.

A complementary one-read interpretation: ||Z||-sqrt(r) converges to N(-log(2)*sqrt(lambda),1/2), whereas the standard normal radius tends to N(0,1/2) with the same centering. For N(0,S), the independent weighted squares give this via Lyapunov, the mean trace shift above, and the square-root expansion; the same-covariance coupling transfers it to Z. The two limiting radius laws give the explicit TV lower bound 2 Phi(log(2)*sqrt(lambda/2))-1. At lambda=0 this bound says nothing about TV, though the W2 limit is zero.
