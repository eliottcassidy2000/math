# 216: Exact optimal finite-radius Gaussian field on regular trees

Source [tree.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound/tex/tree.tex), design and stars consulted. The paper starts with the geometric radial Gaussian field and then improves bisection by a nonlinear local rule. We optimize the initial *linear Gaussian* carrier exactly at every finite radius, without claiming to improve the final nonlinear bisection constant.

Let T_d be the infinite d-regular tree (d>=3), let independent centered standard Gaussians live on vertices, and form X_v=sum_{dist(v,u)<=R} f_dist Z_u. Normalize variance 1. Set N_0=1,N_j=d(d-1)^(j-1) for j>=1 and a_j=sqrt(N_j) f_j. Then sum a_j²=1. Writing A for adjacency acting on radial functions, each adjacent correlation is <f,A f>/d: the sum of the d adjacent correlations is <f,A f>. On the orthonormal shell basis, truncated to R+1 shells, A is exactly the Jacobi matrix J_R with zero diagonal, first off-diagonal sqrt(d), remaining off-diagonals sqrt(d-1). Hence the best adjacent correlation is lambda_R/d, lambda_R its largest eigenvalue, attained by the strictly positive top eigenvector (Perron or elementary recurrence). Gaussian sign disagreement is arccos(lambda_R/d)/pi, so this also minimizes cut density among all such radius-R invariant radial linear Gaussian sign rules.

## Exact root and cutoff

Put b=d-1, x=lambda/(2sqrt(b)), U_j the Chebyshev polynomials of the second kind, U_(-1)=0. The determinant recurrence with initial edge sqrt(d) gives for R>=1
det(lambda I-J_R)=b^((R+1)/2) [U_(R+1)(x)-b^-1 U_(R-1)(x)].
For R=1 lambda=sqrt(d); for R=2 lambda=sqrt(2d-1), directly. All roots lie below 2sqrt b (e.g. the infinite tree adjacency norm is at most this by orienting toward an end and weighted Cauchy-Schwarz; the finite support inequality is strict, since the outer shell has nonzero continuation). The top root is lambda_R=2sqrt b cos theta_R where theta_R is the least positive solution of
sin((R+2)theta)=b^-1 sin(R theta)
in (0,pi). Equivalently, its first root has R theta near pi and
tan(R theta)=-sin(2theta)/(cos(2theta)-1/b).
For R large this gives
theta_R = pi/(R+2b/(b-1)) + O(R^-4)
by Taylor expanding the arctangent phase at zero: R theta = pi - [2b/(b-1)] theta + O(theta³). The smallest root is in this branch for all sufficiently large R (equivalently the positive eigenvector has no internal sign change; the trigonometric recurrence is positive up to the last shell).

Thus
lambda_R/d = 2sqrt(d-1)/d - [sqrt(d-1)/d] * pi²/(R+2(d-1)/(d-2))² + O(R^-4).
For d=3 the effective endpoint correction is exactly +4. The source's geometric profile f_j=b^-j/2 is constant in the normalized shell coordinates except at the root; it yields adjacent correlation 2sqrt b R/[d(1+dR/b)*b/d]? explicitly <f,J_R f>=2sqrt(d)*sqrt(d/b)+2sqrt b*(d/b)*(R-1) = 2dR/sqrt b, variance=1+dR/b, hence rho_geo=2sqrt b R/(b+dR). Its convergence to 2sqrt b/d is order 1/R, strictly slower than the optimal 1/R². The refined profile is a sine envelope on the equal-variance shell coordinates, not a different infinite-radius limit.

For d=3,R=1,2 the best correlations are sqrt3/3 and sqrt5/3. The limiting correlation 2sqrt2/3 is the same as in the source, with a rigorously sharper finite-radius approach. The complete spectral comparison is for radial linear Gaussian fields, not arbitrary local nonlinear fields or the pinned min-sum construction.

Three archive roots: [Moore branch field 27 versus cyclic](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/heraclitus_collatz_27_moore_pythagorean_elliptic_cyclic_paley_20261212.md), [golden Pell rank clocks](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/research/erdos_straus_entire_golden_pell_ray_20261214.md), [signed graph harmonic seam](https://github.com/eliottcassidy2000/math/commit/f6d219a61c45dc7b1b5b54a8292c4125753c81a6). The peer's two-rail graph circulation law and this eigenvalue optimization both replace an arbitrary local potential by a canonical spectral one, but the integer cut correction problem is distinct.
