# Sharp overlap-one PSD repair on a single Grassmannian, all ranks

Extends [Gauss's fixed-rank plane bound](https://github.com/eliottcassidy2000/math/commit/e3872dc8f701bb91d2056f8b9d0316144fd3f5b5) to every d and n>=2d, without demanding consistent mixed-rank or line-square Gram entries. Let K(U,V)=F(dim(U intersect V)) be PSD on Gr_q(d,n), F(0)=0, F(d)=d. Then
 F(1)<=d/N_d, N_d=(q^d-1)/(q-1),
 with equality iff F(k)=d N_k/N_d: the normalized projective-line incidence kernel. This is stronger than full-lattice Bessel, because the line charts need not be present and arbitrary equal-rank PSD cone is allowed.

## Harmonic sphere functions and dual bound
Use [harmonic incidence decomposition](https://github.com/eliottcassidy2000/math/commit/e7ba70a3c6c369c22178602c7715350df75c6e6d) with j=0,...,d. Let E_j be orthogonal projections to these modes, normalized radial functions phi_j(k)=E_j(U,V)/E_j(U,U). Since invariant matrices are functions of intersection dimension, incidence matrices span them (q-binomial triangular); each diagonalizes in these modes. PSD gives F(k)=sum_j w_j phi_j(k) with w_j>=0 and sum w_j=d. Put c=1-1/N_d. We prove
 phi_j(1)-c phi_j(0)<=1/N_d,
 equality exactly j=0,1. Summing and F(0)=0 proves upper; equality restricts support to constant and first harmonic. These kernels are exactly linear combinations of 1 and N_k, so diagonal and F0 force stated repair.

For proof evaluate radial functions via adjacency operators A_0 (intersection zero) and A_1 (intersection one): phi_j(k)=their eigenvalue at harmonic j divided by valency (trace E_j A_k). On pushed harmonic vector B_j h, count d-spaces containing a fixed j-space J. If J disjoint from U, number of disjoint extensions is D_j=q^{d(d-j)}[n-d-j,d-j]. Otherwise zero. Expanding indicator of zero intersection in q-binomial basis, only coefficient of [dim(J cap U),j] remains against h, giving
 phi_j(0)=(-1)^j q^{-dj+j(j-1)/2} [n-d-j,d-j]/[n-d,d].
For intersection-one operator the extension counts are
 A=q^{(d-1)(d-j-1)} N_d [n-d-j,d-j-1] for J disjoint U (A=0 if j=d),
 B=q^{(d-1)(d-j)}[n-d-j+1,d-j] for dim(J cap U)=1,
 zero otherwise.
This follows by selecting quotient extension that intersects image of U in 1 or 0 dimensions respectively; standard disjoint complement count by graphs of linear maps. q-binomial inversion on functions supported at 0,1 gives
 phi_j(1)=(-1)^j q^{j(j-1)/2} A/V1 + (-1)^(j-1) q^{(j-1)(j-2)/2} N_j B/V1
 for j>=1, with V1=q^{(d-1)^2} N_d [n-d,d-1] the valency. For j0 phi0=1; j1 is affine in N_k because its incidence projector is line Gram minus constant, giving equality directly.

## Strict inequality for higher modes
Since n>=2d, all q-binomial ratios below are <=1 (simultaneously reduce top and bottom while top-minus-bottom unchanged). If j even>=2, phi_j(0)>=0 and the positive term of phi_j(1) is at most q^{j(j-1)/2-(d-1)j}<=q^{3-2d}. For d>=3 this <1/N_d because N_d<q^d/(q-1). At d=2,j=2 positive term zero, so strict also.
If j odd>=3, discard the negative A term and add c abs(phi_j(0)). Multiplying by N_d gives at most
 N_j q^{(j-1)(j-2)/2-(d-1)(j-1)}+(N_d-1)q^{-dj+j(j-1)/2}.
For d>=4, first < q^(6-2d)/(q-1), second < q^(3-2d)/(q-1), since their upper exponents maximize at j=3. Sum <1. At d=3,j=3, bound N_3 q^-3+(N_3-1)q^-6<1 for q>=2 (largest q2 gives 7/8+6/64=31/32). Thus strict for all higher modes, proving unique optimum. d=1 trivial.

Exact LP checks q2,d2..6,n=2d,...,2d+2 recovered the normalized incidence solution before analytic proof. This is a stronger equal-rank geometry than requiring a common line register in advance. It does not assert positivity for arbitrary nonequal covariance graphs or any absolute-shtuka construction.

Roots: harmonic Grassmannian inertia, [line-normalized minimal repair](https://github.com/eliottcassidy2000/math/commit/85fe01232ea8106512fb10e8731cf4823f23acd9), [projective frames](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-prime-projective-frame-dual-cube-sharp-one-erasure.md), [balanced-clock spectral compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-spectral-compression-deletion-guarantee.md). The sharp dual inequality certifies why a richer same-rank kernel cannot evade the exponential overlap tariff.
