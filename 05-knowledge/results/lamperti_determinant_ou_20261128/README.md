# Two logarithms, two dimensions, and the determinant OU observable

2026-11-28. A normalized random walk has two distinct sources of logarithms: exponential reparametrization makes the Gaussian model stationary, then a Gaussian tail sets the extreme threshold. The attached [Alpoge paper](https://arxiv.org/abs/1412.7574) supplies a useful non-Gaussian test of the distinction: its determinant powers are exact Ornstein–Uhlenbeck eigenobservables, but their extreme scale is a power of the Gaussian one, not a Gaussian threshold with a different time constant.

## 1. What changes from two to three dimensions

For standard \(d\)-dimensional Brownian motion \(B\), set
\[
X(s)=e^{-s/2}B(e^s).
\]
This is exactly stationary Gaussian with covariance \(e^{-|s-t|/2}I_d\), i.e. an OU process with drift rate \(1/2\). In particular \(B(k)/\sqrt k=X(\log k)\). Weak approximation alone does not justify maxima on this growing, uneven time mesh; for discrete sums use the applicable Darling–Erdős theorem or a sufficiently strong coupling. The [Euclidean Darling–Erdős theorem of Dierickx and Einmahl](https://arxiv.org/abs/1608.04549) applies in particular to bounded i.i.d. increments with mean zero and identity covariance.

The inner logarithm sets the horizon \(T=\log N\). A one-time Gaussian tail contributes \(e^{-u^2/2}\), so balancing a horizon factor \(T\) against that exponential gives \(u\sim\sqrt{2\log T}=\sqrt{2\log\log N}\) at leading order. Thus the outer map for the threshold itself is \(u\mapsto\sqrt{2\log u}\), not \(\sqrt2\,\log u\); for the squared threshold the outer map is \(u\mapsto2\log u\). The heuristic only gives the leading scale, not the centering correction.

For \(M_{d,N}=\max_{k\le N}|S_k|/\sqrt{k}\) with the covariance normalized to \(I_d\), write \(L=\log\log N\). The theorem gives a standard Gumbel limit for
\[
\sqrt{2L}\,M_{d,N}-[2L+\tfrac d2\log L-\log\Gamma(d/2)].
\]
Consequently going from two to three dimensions adds \(\tfrac12\log L+\log(2/\sqrt\pi)\) to the centering in these normalized units. The leading scale does not change. For the usual simple nearest-neighbor walk on \(\mathbb Z^d\) one must use \(\sqrt d\,S_k\) in this comparison. In the unwhitened radius the leading scale is smaller by \(1/\sqrt d\).

The distinct recurrence transition depends on return probabilities of order \(k^{-d/2}\) along even times. Their sum diverges logarithmically in two dimensions and converges in three; see [Lawler's random-walk notes](https://www.math.uchicago.edu/~lawler/russia.pdf). The dimension-two return logarithm is not the logarithm of the time window in Lamperti's transform. One concerns revisiting a lattice point, the other tracks normalized radial excursions. Nor does treating consecutive OU times as independent yield the displayed Gumbel centering: independent Gaussian radii have a one-time tail proportional to \(u^{d-2}e^{-u^2/2}\), whereas the [continuous OU extreme cluster factor](https://arxiv.org/abs/1309.0255) has order \(u^2\) (correlation drops linearly near zero). The displayed theorem supplies the exact correction for sums.

## 2. An exact dynamical interpretation of the attachment's norm

Take an \(n\times n\) matrix \(G\) of independent standard complex Gaussians (\(\mathbb E|G_{ij}|^2=1\)), and set \(P(G)=\det(G)^k\), \(k\ge1\), of degree \(D=nk\). The elementary complex Gaussian monomial rule is
\[
\mathbb E[G^\alpha\overline{G^\beta}]=[\alpha=\beta]\alpha!.
\]
It follows by integrating the argument and then the radius of each entry. In particular Alpoge's factorial sum for the coefficients of \(P\) is exactly \(\mathbb E|P(G)|^2\). The Latin-square signed count is one coefficient at \(k=n\), not a sum of independent random signs. The paper's bound is an orthogonality/energy argument.

For stationary entrywise matrix OU \(G_s\) with the same one-point law, write \(G_{s+h}=e^{-h/2}G_s+\sqrt{1-e^{-h}}\,G'\) with independent \(G'\). Every term containing a positive holomorphic power of a noise entry averages to zero by circular symmetry. Thus
\[
\mathbb E[P(G_{s+h})\mid G_s]=e^{-Dh/2}P(G_s),\qquad
\mathbb E[P(G_{s+h})\overline{P(G_s)}]
=e^{-Dh/2}\prod_{i=1}^n\frac{(k+i-1)!}{(i-1)!}.
\]
The mean is zero. The moment formula is Alpoge's theorem, or follows again by column Gram–Schmidt: \(|\det G|^2\) is the product of independent gamma variables of shapes \(n,n-1,\dots,1\) and scale 1. Conditional on the preceding columns the residual projection is a standard complex Gaussian in the remaining dimension; its squared norm has that gamma law independently of the previous residual norms.

This is analogous to the [repo's metagraph relaxation experiment](../reversible_markov_s295.out), but here the eigenfunction and its time constant \(2/D\) are exact. It is **not** a scalar Gaussian OU process: the tails below differ from a Gaussian unless \(D=1\). In particular no limit theorem for the finite tournament metagraph is inferred from its fitted drift.

## 3. Two exact extreme-scale results for the determinant

**Iterated-logarithm scale.** Let \(S_m\) be a sum of i.i.d. centered complex matrices, with covariance \(\tfrac12 I_{2n^2}\) in real coordinates. Then almost surely
\[
\limsup_{m\to\infty}
\frac{|\det S_m|^k}{(m\log\log m)^{nk/2}}=n^{-nk/2}.
\]
To see this, the normalized matrices \(Y_m=S_m/\sqrt{m\log\log m}\) have asymptotic upper radius 1 by the scalar LIL in finitely many directions of an arbitrarily fine spherical net, followed by mesh size tending to zero. The scalar LIL in the direction \(I_n/\sqrt n\) gives a subsequence with projection tending to 1. Along it \(Y_m\) tends to \(I_n/\sqrt n\) by the upper radius bound. For any matrix, AM–GM applied to squared singular values gives \(|\det Y|^k\le(\|Y\|_F^2/n)^{nk/2}\). Equality at the indicated direction proves the sharp constant. No matrix Gaussian assumption is required for this conclusion; finite covariance suffices.

**One-time Gaussian tail and independent sampling.** For \(r=u^{2/(nk)}\), the Gaussian determinant satisfies
\[
\Pr(|P(G)|>u)\sim C_n\,r^\beta e^{-nr},
\qquad
\beta=(n^2-1)/2,\quad C_n=\frac{(2\pi)^{(n-1)/2}}{\sqrt n\prod_{j=1}^n\Gamma(j)}.
\]
Here is the saddle calculation. In the gamma density integral for \(\prod_j x_j>r^n\), put \(x_j=r\exp(\eta+t_j)\), \(t_n=-\sum_{j<n}t_j\), \(\eta>0\). The log-coordinate Jacobian is \(n\), and the phase is \(e^\eta\sum e^{t_j}\) with minimum \(n\) at the single boundary point \((0,0)\). The inward derivative there is \(n\), and the tangential Hessian is \(I+\mathbf1\mathbf1^\top\) in \(n-1\) variables, determinant \(n\). Expanding \(\eta\) on scale \(r^{-1}\), and \(t\) on scale \(r^{-1/2}\), gives the factor \(r^{-1}(2\pi/r)^{(n-1)/2}/\sqrt n\) after cancelling the log-coordinate Jacobian with the integral in \(\eta\). The density supplies \(r^{\sum j}/\prod\Gamma(j)\). Outside any fixed neighborhood of the minimizer the phase exceeds \(n\) by a uniform positive amount; it grows at least exponentially in \(\max(\eta,\|t\|)\) there, giving an integrable dominating tail. In the rescaled neighborhood the linear-plus-quadratic lower bound supplies domination. This proves the asymptotic (including the empty tangential integral for \(n=1\)).

For \(T\) **independent** Ginibre matrices, set \(V_T\) to the maximum of their \(|P|\) values. The tail formula gives a standard Gumbel limit for
\[
n V_T^{2/(nk)}-\left[\log T+\beta\log\log T+\log C_n-\beta\log n\right].
\]
Indeed at that shifted threshold \(T\) times the one-point tail tends to \(e^{-x}\), and independence gives the claimed CDF. This proves an extreme-value scale for an explicit distribution behind the attachment. The continuous matrix OU second-order law would have to account for excursion clusters near the equal-singular-value maximizing manifold; the one-point saddle result does not settle that law or strengthen the deterministic Latin-square coefficient bound.

## Replay

Run python3 replay.py. It checks the gamma moment against the factorial norm for multiple parameters, the dimension-two determinant tail against direct gamma integration, and the exact temporal covariance with a deterministic polynomial comparison on a small matrix.
