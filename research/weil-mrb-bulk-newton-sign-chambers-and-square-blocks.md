# MRB Newton signs when depth and starting index grow together

**Result.** For the hypercube edge excess \(a_n=n^{1/n}-1\), the bulk regime of its signed difference triangle has alternating open sign chambers at arbitrarily large slopes. Every such chamber gives linear-length same-sign runs in each sufficiently deep row. No nonzero fixed finite shift filter can erase the tail oscillations. Burns's grouped square blocks and the shifted Euler remainder have the same bulk sign chambers. This is a real-valued linear difference theorem, not a claim about the arithmetic nature of the MRB constant or about consecutive prime gaps.

## 1. Sources and the distinction between three limits

Burns's [Geometry](https://marvinrayburns.com/ThegeometryV11.pdf) interprets \(a_n\) as the excess edge of a cube of content \(n\). His [revised Lebsir paper, §§2–4](https://www.academia.edu/180816586/What_Lebsirs_Prime_Progressions_Gave_the_MRB_Problem_Square_Interval_Symmetry_Pronic_Centers_and_Euler_Polynomial_Corrections) regroups at the even centers \(m(m+1)\); its equation (3) uses the corrected factor \((-1)^d\) on symmetric curvature terms, as in the [archive audit](https://github.com/eliottcassidy2000/math/blob/095ef14e1e88351526125b56f2679ed5d7d40cbe/05-knowledge/results/session31_mirror_mrb_20261022/square-blocks/AUDIT.md). This regrouping does not need Lebsir's prime-progression hypothesis. Burns's [Analytic Structure, §§2–3](https://www.academia.edu/171694177/The_Analytic_Structure_of_the_MRB_Constant_Abel_Plana_Summation_Reciprocal_Residues_and_a_Universal_Greedy_Expansion) supplies the reciprocal contour residues; [Greedy Residue with Geometry, §§2–4](https://www.academia.edu/175280204/A_Convergent_Greedy_Residue_with_Geometry_Ramanujan_and_Michele_Nardellis_Version) distinguishes the global odd harmonics of the alternating functional from the CM comparison for the single residue \(A(8)\). The [Many Worlds source notes](https://github.com/eliottcassidy2000/math/blob/840e8260ea76990bb6e6fcd3f4225e3bd4303bed/05-knowledge/results/chanpak_mrb_leech_clock_20261114/MRB_LEECH_SOURCES.md) also record the logarithmic-gain subtraction in Burns's supplied full manuscript: it is summable over the ordinary sequence, but truncating the nonlinear layers is not safe for bulk difference signs (see below). These are different operators.

The [archived Rice saddle result](https://github.com/eliottcassidy2000/math/blob/840e8260ea76990bb6e6fcd3f4225e3bd4303bed/05-knowledge/results/mrb_euler_complex_saddle_sign_changes_20261210.md) keeps the start fixed and sends the order to infinity. The [factorial/Poisson observer](https://github.com/eliottcassidy2000/math/blob/840e8260ea76990bb6e6fcd3f4225e3bd4303bed/research/weil-mrb-factorial-poisson-exponential-error-and-converse-selector.md) randomizes the cutoff; it provides the signed Laplace kernel used below. Here both indices tend to infinity on a finite nonzero slope. None of these three limits can be substituted for the other. Nemenyi's [bounded-frequency MRB deformation](https://github.com/eliottcassidy2000/math/blob/840e8260ea76990bb6e6fcd3f4225e3bd4303bed/05-knowledge/results/mrb_signed_laplace_zero_geometry_20261210.md) is yet another transform, whose single negative band is not the one below.

## 2. The bulk observer is a beta window

For \(c>0\), let \(a_n(c)=\exp(c\log(n)/n)-1\) and set \(g(t)=-\log t-\gamma\) and
\[
 f_c(t)=\sum_{j\ge1}\frac{c^j}{j!}g^{*j}(t).
\]
Here \(c=1\) is Burns's edge excess. Weighted \(L^1(e^{-st}dt)\) convergence holds for every \(s>0\) by the convolution norm bound. The gamma integral gives \(\mathcal L g(s)=\log s/s\), so \(\mathcal L f_c(s)=F_c(s):=\exp(c\log(s)/s)-1\).
The density is continuous for \(t>0\). On \(0<t\le T\), use \(|g(t)|\le C_T t^{-1/2}\). The convolution bound is \(C_T^j\Gamma(1/2)^j t^{j/2-1}/\Gamma(j/2)\); local uniform convergence follows, and each convolution is continuous by its fixed simplex integral and dominated convergence. This specifies a pointwise representative, not just a density almost everywhere.

Write \(D_k a_n=\sum_{j=0}^k(-1)^j\binom{k}{j}a_{n+j}\). Then
\[
 \frac{D_k a_n(c)}{B(n,k+1)}
   =\frac{1}{B(n,k+1)}\int_0^1 x^{n-1}(1-x)^k f_c(-\log x)\,dx.
\]
If \(k/n\to r\in(0,\infty)\), this converges to \(f_c(\log(1+r))\). More precisely, the same formula with \(r=k/n\) has a uniform \(o(1)\) error on any compact subinterval of \((0,\infty)\). Indeed the log weight divided by \(n\) converges there, on interior compact sets, to \(\log x+r\log(1-x)\), whose unique maximum is \(x_r=1/(1+r)\). Outside an arbitrarily small neighborhood of \(x_r\), the normalized weight is exponentially small in supremum norm, uniformly for the specified ratios. To see this including the endpoints, maximize the exact log-weight with exponents \(n-1,k\); its maximum is \(x_*=(n-1)/(n-1+k)\), uniformly interior, and its log second derivative divided by \(n\) is bounded above by a negative constant on \((0,1)\). Lower-bound the normalizing integral on a short interior interval about \(x_*\) with less than half the log-weight loss on the outer complement. The outer integral against \(f_c(-\log x)\) is then negligible because its absolute integral is finite by weighted \(L^1\) at \(s=1\). Uniform continuity handles the inner integral.

## 3. Infinitely many bulk signs, without a complex saddle

First \(f_c(t)>0\) for \(0<t<e^{-\gamma}\), because \(g\) is positive there and each convolution only uses smaller positive arguments. Consequently a whole explicit initial slope range \(0<r<\exp(e^{-\gamma})-1\) is positive in the bulk. At the other end, **both signs occur beyond every finite \(T\)**.

For every positive integer \(j\),
\[
 (-1)^j F_c^{(j)}(s)=\int_0^\infty t^j e^{-st} f_c(t)\,dt
       \ \longrightarrow\ 0\quad (s\downarrow 0).
\]
Differentiation under the integral uses the weighted bounds at \(s/2\). The limit holds since the exponential term is flat at \(s=0^+\): every derivative is that exponential times a finite sum of powers of \(\log s\) and \(s^{-1}\). If \(f_c\) had one weak sign after some \(T>0\), monotone convergence on the tail and dominated convergence on the compact part would give
\[
 \int_T^\infty t^j |f_c(t)|\,dt
       =\left|\int_0^T t^j f_c(t)\,dt\right|
       \le T^j\int_0^T |f_c(t)|\,dt.
\]
For any \(L>T\), divide by \(L^j\) and let \(j\to\infty\). There is no mass beyond \(L\), so the density is compactly supported. This is impossible: its Laplace transform would be entire with value \(-1\) and all higher derivatives zero at the origin, hence constant, contrary to \(F_c(1)=0\).

Continuity now gives alternating disjoint open intervals of slopes, as far out as desired, on which the limit is strictly positive or negative. On a closed interval \([r_1,r_2]\) inside one chamber, all sufficiently deep rows \(k\) have that strict sign at every integer column \(k/r_2\le n\le k/r_1\). In particular these are runs of length at least \(k(1/r_1-1/r_2)-1\), eventually with both signs present in each sufficiently deep row. Replacing the cube-edge excess by its first logarithmic gain \(c\log n/n\) replaces \(f_c\) by \(cg\); that observer has only one sign change. Thus an absolutely summable nonlinear correction can create infinitely many additional sign chambers. This is a distinct mechanism from alternating ordinary partial sums or fixed-start high differences.

## 4. What grouping keeps, and a test for the prime lane

Apply any nonzero finite shift filter \(\sum_{\ell=0}^d p_\ell E^\ell\), with \(E a_n=a_{n+1}\). The same beta limit is multiplied by \(P(x_r)=\sum p_\ell x_r^\ell\). The polynomial has constant strict sign on some \(0<x<\delta\); it cannot remove both signs in all sufficiently large slope chambers. This is a statement about real filters, not about reducing a binomial stencil modulo a prime.

For Burns's odd-length square block, take the window from \(m^2\) through \((m+1)^2-1\), keep its length \(2m+1\) fixed while taking differences in its starting index, and remove the external sign \((-1)^{m^2}\). The multiplier is the exact geometric sum
\[
 1-x+x^2-\cdots+x^{2m}=\frac{1+x^{2m+1}}{1+x}.
\]
It is bounded on the unit interval and tends uniformly to \(1/(1+x)\) on each interior compact set. Thus at \(n=m^2\) and \(k/m^2\) in a compact positive slope range the bulk limit is \(f_1(\log(1+r))/(1+x_r)\); all of the chambers survive. Likewise, if
\[
 R_{n,k}=\sum_{j\ge0}(-1)^j a_{n+j}
           -\sum_{j=0}^{k-1}\frac{D_j a_n}{2^{j+1}},
\]
then \(2^k R_{n,k}/B(n,k+1)\) has the same limit: the finite Euler geometric tail multiplies the beta kernel by \(1/(1+x)\) exactly. The alternating infinite sum is justified by its bounded finite geometric multipliers and weighted integrability. No appeal to a numerical sign plot is needed.

The archived signed Pascal stencil for the [Gilbreath right-edge prime-sign test](https://github.com/eliottcassidy2000/math/blob/c2d36cf6f155c0d6910fce19dc70e0803f2a6984/research/gilbreath_right_edge_cap_lucas_folded_prime_sign_second_moment_20261214.md) motivates retaining the sign before reduction or taking absolute values. A concrete model obstruction is that even a decreasing analytic input, with controlled fixed-order curvature and the full pre-fold Pascal stencil, can have wide sign runs of both signs at depth proportional to position. To turn prime-gap models into a wall argument would require a new input, such as an adjacency constraint or actual folded magnitudes; the linear MRB runs do not refute a prime-specific bound. For a parallel Gaussian observer, see [Littlewood’s contour-blur test](https://github.com/eliottcassidy2000/math/blob/918d49038d5bf5edbd33f92381da8ee0de14e3d5/research/littlewood-mrb-gaussian-blur-cannot-recover-finite-contour.md), based on Christopher D. Long’s [Hexagon paper](https://hexagonmath.org/2612.05537). Gaussian blur and the beta window both select scales, but Littlewood’s recovery result concerns compact vertical frequencies, not this signed Laplace density. The unrelated arXiv article with the same number is not the supplied Hexagon paper.
