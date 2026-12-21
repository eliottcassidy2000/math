# All prime-weight Gaussian legs and their exact residual budgets

The [two-scale MRB result](https://github.com/eliottcassidy2000/math/blob/c2dca8c866ff1f14ba67f216ea28e059bd51daee/research/mrb-prime-phase-real-intervals-two-scale-gaussian.md) identifies the first two *actual* normalized fluctuations with the same-sign prime sums carrying weights p^(-1) and p^(-2). Its correlation sqrt(3)/2 is the first case of a Hilbert moment matrix. The higher coordinates below are new diagnostics on the same sign bank; they are not claimed to be higher-order residuals of the MRB scalar.

Let X_(P,r)=(sum_(p>P) eps_p/p^r)/(sum_(p>P) p^(-2r))^(1/2), where the eps_p are independent fair signs. For every fixed d, the vector with r=1,...,d converges to a centered Gaussian with covariance
[
G_{rs}=\frac{\sqrt{(2r-1)(2s-1)}}{r+s-1}.
]
Indeed the prime number theorem and partial summation give sum_(p>P) p^(-u) ~ P^(1-u)/((u-1)log P) for fixed u>1. Every linear combination is a triangular array of centered independent variables with uniformly maximal summand O_d(sqrt(log P/P)); the variances converge, and the Lindeberg criterion gives the joint law. With finitely or countably many p in a row this argument is unchanged, using the L² convergence of each row and the product characteristic function.

The mechanism is simply the ordinary L² inner product on [0,1]. The limiting r-th leg is the normalized monomial sqrt(2r-1) x^(r-1). In fact scaled prime weights with x=P/p satisfy log(P)/P sum_(p>P)(P/p)^u → 1/(u-1) for u>1. The monomials in the Gram model have one smaller degree because this measure on x has limiting density x^(-2).

Take the shifted Legendre polynomial L_j(x)=(1/j!)(d/dx)^j[x^j(x−1)^j]. Integrating by parts shows it is orthogonal to lower degrees. Its leading coefficient is binom(2j,j), and integrating by parts against x^j followed by the beta integral gives its squared norm 1/(2j+1). Consequently the residual standard deviation of X_r after optimal linear subtraction of all earlier X's is exactly
[
\frac{1}{\binom{2r-2}{r-1}}.
]
The determinant of the normalized d-leg Gram matrix is the product of the squared residuals. In particular the first residuals are 1, 1/2, 1/6, 1/20, 1/70, and the d=3 determinant is 1/144. These are not new MRB parameter identities. For r=3 the new independent direction, in the unit-variance coordinates, is explicitly 6X_3−2sqrt(15) X_2+sqrt(5) X_1; this follows from L_2=6x²−6x+1. Orthogonal directions are independent in the joint Gaussian limit, not necessarily in the finite bank.

This links the [half-address Pythagorean split](./euler-two-half-charts-k4-erasure.md) to the prime-weight clock through the operation of subtracting projections while preserving labels. The residual is central-binomial here, not dyadic Smith torsion. The [signed MRB Hankel form](./euler-mrb-moment-inertia-two-unbounded-shores.md) is different again: no positive Legendre Gram argument applies to that signed form.
