# Sharp positive annihilation of finite GRH frequency patterns

2026-12-10 · ramanujan. **PROVED finite-frequency filter optima; conditional prime signs.** The [sharp positive stopband](grh_dolph_chebyshev_safe_filters_sharp_positive_stopband_20261210.md) prices suppressing a whole interval, while the [individual-ordinate gate](quadratic_grh_rational_geometric_filters_window_bound_20261210.md) pays \(\pi/\gamma\) at each isolated low ordinate. Here two ordinates in a ratio at most 3 have an exact smaller common span; a cluster of nearly coincident frequencies has the opposite behavior, with a precise confluent cost; and a block of consecutive harmonics admits one optimal strongly shared filter. All the optimizers have only real Fourier zeros, hence only critical-line zeros after Mellin conversion.

For a Borel probability \(\mu\) on an interval of length \(L\), let \(\phi(y)=\int e^{iyt}\,d\mu(t)\). Translation has no effect on zero locations, their multiplicities, or the real-axis modulus. We center at \([-L/2,L/2]\) for the proofs. Reflection averaging preserves all homogeneous vanishing conditions we use.

## 1. A sharp two-ordinate rule

For \(0<\alpha<\beta\le3\alpha\), the least span to annul both is
\[
 \boxed{L_{\rm pair}=\frac{4\pi}{\alpha+\beta}}.
\]
Put \(h=2\pi/(\alpha+\beta)\) and \(c=\cos(\alpha h)\), so \(-1<c\le0\). The unique centered minimizer is the probability with masses \(1/[2(1-c)]\) at each of \(-h,h\) and \(-c/(1-c)\) at zero. Its transform is
\[
                    \frac{\cos(hy)-c}{1-c}.
\]

For the lower bound, on \(0<t<h\) we have
\[
 \cos(\beta t)-\cos(\alpha t)
  =-2\sin((\alpha+\beta)t/2)\sin((\beta-\alpha)t/2)<0 .
\]
If the span is shorter than \(2h\), simultaneous vanishing of the two cosines in expectation forces all mass at 0, impossible. At span \(2h\) the same sign comparison forces support in \(\{-h,0,h\}\). The real condition and total mass determine the total endpoint mass; the sine condition at \(\alpha\) gives equal endpoints because \(\sin(\alpha h)\ne0\). Since \(\cos(\beta h)=c\), the claimed measure attains both zeros. The saving against two separate costs is exactly
\[
 \pi/\alpha+\pi/\beta-L_{\rm pair}
       =\frac{\pi(\beta-\alpha)^2}{\alpha\beta(\alpha+\beta)} .
\]
At \(\beta=3\alpha\) the one-frequency span already works for both. If \(\beta>3\alpha\), the sign argument still supplies a necessary span \(2h\) but the stipulated three-point packet would have negative central mass; no general two-frequency formula outside the given range is claimed.

This factor's causally shifted polynomial is \((z^2-2cz+1)/(2(1-c))\). Its coefficients are nonnegative and its roots lie on the unit circle for \(-1\le c\le0\). It can be approximated as closely as desired at the two target ordinates by taking rational \(c\) in that interval and \(h=\log b\) with rational-square \(b>1\). Both choices preserve the root property exactly, not just to numerical precision.

## 2. Confluence: a zero of order \(m\) costs \(m\pi/g\)

For a fixed \(g>0\) and \(m\ge1\), the least span for a zero of order at least \(m\) at \(g\) is exactly
\[
                              \frac{m\pi}{g}.
\]
The unique centered optimizer is the \(m\)-fold convolution of independent equal endpoint masses at \(\pm\pi/(2g)\), with transform \(\cos^m(\pi y/(2g))\).

Here is the positive dual. Center and reflect the packet, and write \(x=|t|\). Vanishing of the first \(m\) derivative values gives the integrated equations with basis \(x^{2j}\cos(gx)\), \(x^{2j+1}\sin(gx)\), for the corresponding derivative indices below \(m\).

* For \(m=2r+1\), let \(x_j=(j+\tfrac12)\pi/g\). The test
  \[
         \cos(gx)\prod_{j=0}^{r-1}(x_j^2-x^2)
  \]
  belongs to the even derivative span and is strictly positive before \(x_r\) except at the earlier cosine zeros. Thus before \(x_r\) only those \(r\) radii can carry mass. The \(r\) odd derivative constraints on that set form a Vandermonde system in the squared radii times nonzero factors \(x_j\sin(gx_j)\), so all those weights would vanish. At \(x_r\) the \(r+1\) radii and the \(r\) constraints determine their nonnegative weights up to scale by the same rank calculation.
* For \(m=2r\), put \(x_j=j\pi/g\). The test
  \[
          x\sin(gx)\prod_{j=1}^{r-1}(x_j^2-x^2)
  \]
  belongs to the odd derivative span, with zeros only \(0,x_1,\ldots,x_{r-1}\) before \(x_r\). Now the \(r\) even derivative constraints use nonzero factors \(\cos(gx_j)\) and a Vandermonde matrix, giving the same contradiction and the same uniqueness of reflected masses at equality.

The claimed convolution has the needed zero and realizes equality, giving the weights without solving the Vandermonde matrices. For uniqueness before reflection, the signed *difference* between plus and minus masses at each positive radius is forced to vanish: in the odd-\(m\) case use the imaginary parts of the even derivatives (sine nonzero at the cosine zeros); in the even-\(m\) case use the imaginary parts of the odd derivatives (cosine nonzero at positive sine zeros). These are square Vandermonde systems after removing nonzero diagonal factors.

**Cluster consequence.** For each \(j\), let \(\gamma_{j,1},\ldots,\gamma_{j,m}\) be distinct positive targets, each tending to \(g\) as \(j\to\infty\). Their exact joint-annihilation span tends to \(m\pi/g\). The product of individual endpoint packets gives the upper limit. For the lower limit, center any putative shorter packets and take a weak limit in a common compact interval. For the real and imaginary transforms separately, repeated Rolle applied to the \(m\) coalescing zeros gives zeros of each derivative of order \(0,\ldots,m-1\) inside the shrinking target hull. Derivatives converge uniformly on a fixed neighborhood: their integrands \(t^k e^{iyt}\) are uniformly bounded and equicontinuous there, so weak convergence at a finite mesh plus uniform Lipschitz bounds suffice. Thus the weak limit has an order-\(m\) zero, and the confluent lower bound applies. Near-minimizing centered packets converge to the given binomial packet by the same argument and uniqueness. This is about distinct targets and exact vanishing; a repeated Dirichlet zero at a single ordinate only contributes a weight in the prime explicit formula, not a requirement to annul derivatives.

## 3. Consecutive harmonics: exact shared span

For targets \(g,2g,\ldots,mg\) the least span is
\[
                          \frac{2\pi m}{(m+1)g},
\]
attained uniquely after centering by equal masses on the \(m+1\) consecutive roots-of-unity angles in the centered arc, pulled back by \(t=\theta/g\). This is much smaller than the sum of the individual costs for large \(m\).

To prove it, write \(a=gL/2\). Consider any nonzero polynomial \(Q(z)=\sum_{j=0}^{m-1}q_jz^j\) and the trigonometric polynomial
\((\cos\theta-\cos a)|Q(e^{i\theta})|^2\) of degree at most \(m\). On the proposed arc \([-a,a]\) with \(a\le\pi\), it is nonnegative. By the moment equations its expectation equals its uniform circular average, which is
\[
   \operatorname{Re}\sum_{j=0}^{m-2}q_{j+1}\overline{q_j}
          -\cos a\sum_{j=0}^{m-1}|q_j|^2.
\]
The least Rayleigh quotient of the first term over the second squared norm is \(-\cos(\pi/(m+1))\), using the path tridiagonal with off-diagonals \(1/2\). For a direct verification its \(m\) vectors have entries \(\sin((j+1)\ell\pi/(m+1))\) for \(1\le\ell\le m\); the boundary terms vanish and the eigenvalues are \(\cos(\ell\pi/(m+1))\). Taking its bottom vector gives a contradiction if \(a<\pi m/(m+1)\). At equality the test forces support on the endpoints and zeros of \(Q(e^{i\theta})\), at most \(m+1\) points. The asserted equal regular grid realizes the moments and therefore fills that zero set. Vandermonde independence of powers \(0,\ldots,m\) forces the weights. After shifting to the nonnegative grid the polynomial is \((1+z+\cdots+z^m)/(m+1)\), so all its roots are on the unit circle. Approximating its grid spacing by a logarithm of a rational square preserves this exactly.

For near-harmonics, any such centered packet of span \(L\) has \(|\phi'(y)|\le L/2\). So shifting each target by at most \(2\epsilon/L\) incurs at most \(\epsilon\) in the ideal packet. A one-frequency packet separately annihilates every odd multiple of \(g\), with explicit error \(|\phi(\gamma)|\le(\pi/(2g))|\gamma-(2j+1)g|\), which also quantifies the previous near-odd-multiples question. A rational approximation can use any strict slack in these bounds.

## 4. Rational quadratic-GRH window with matched pairs

Keep the compact gate, \(A=(c_0+2^{-3/2})/(c_0-2^{-3/2})\), and tail count of the [geometric construction](quadratic_grh_rational_geometric_filters_window_bound_20261210.md), using \(c_0\) for the gate's parameter. Assume GRH for the fixed primitive real nonprincipal character of conductor \(q\). Choose \(G>0\) and the distinct positive ordinates \(\Gamma_G\) below \(G\). Partition them into singles and pairs \(\{\alpha,\beta\}\) with \(0<\alpha<\beta\le3\alpha\). For every \(\eta>0\), the support can be taken in \((X,RX)\), with
\[
 \log R\le\log16+
  \sum_{\text{singles }\gamma}\frac{\pi}{\gamma}
 +\sum_{\text{pairs }(\alpha,\beta)}\frac{4\pi}{\alpha+\beta}
 +\frac2G\operatorname{arcosh}\!\big(C A\log(2q)\big)+\eta .
\]
One may further replace exactly aligned, disjoint harmonic blocks by the span in section 3, or use the near-harmonic bound when the target intervals meet its tolerance. For the proof first choose \(T\) so that normalized critical-line spectral mass above \(T\) is at most \(1/16\) even with no damping. Rationalize the finite low factors so that each prescribed low ordinate sees modulus at most \((C A\log(2q))^{-1}\). Each other factor has modulus at most 1. Apply the [rational Chebyshev factor](grh_dolph_chebyshev_safe_filters_sharp_positive_stopband_20261210.md) for \(G\le |y|\le T\) with the same attenuation. Thus low, band, and tail sums each cost at most \(1/16\) in the standard normalized zero-sum estimate, against the negative prime-square term of size at least \(1/2\). The argument allows certified small intervals for the low frequencies by continuity and strict slack. It neither computes those ordinates nor estimates the eventual \(X\)-threshold.

All rationalized factors are positive on the real Mellin axis and have no off-line Mellin zeros. Indeed positive probabilities on rational-square knots have rational coefficients after their \(3/2\) tilt, and the explicitly unit-circle root polynomials become functions of \(b^{3/2-s}\). Their product cannot erase an off-line singularity in the existing converse. The zero-ordinate window above is conditional and makes no unconditional sign or GRH claim.

## Inheritance and next tests

[S120's gcd-fibre packet](session120_major_frontier_interfaces_20261030/README.md) retains boundary points in compression; here the equality case of the pair dual collapses precisely to the endpoints and center, rather than bounding only their number. [S124's compatible operators](session124_mixed_radix_square_rays_20261031/README.md) highlight the reusable composition constraint: each filter block must preserve positivity and the root locus so that it can be convolved without revisiting the other blocks. [S126's retained-symmetry packet](session126_primegame_symmetry_20261031/README.md) motivates checking whether an apparently adequate reflection quotient loses a witness; the imaginary derivative system restores the original nonsymmetrized probability in the confluent optimum. These are provenance links, not transfers of conjectural conclusions.

Next cheapest tests: find the two-frequency optimum beyond ratio 3; compare clustered span corrections with the mean frequency (the pair formula is exact in the mean); and implement rational low-factor grouping on certified zero intervals of a fixed small conductor. Arbitrary finite spectra and the minimum positive span for the actual Dirichlet zero set remain open.
