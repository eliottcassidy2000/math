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
At \(\beta=3\alpha\) the one-frequency span already works for both. If \(\beta>3\alpha\), the sign argument still supplies a necessary span \(2h\) but the stipulated three-point packet would have negative central mass; the general unrestricted formula and its safety limitation are given in Section 5.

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


## 5. Arbitrary two-frequency ratios, and a strict safety gap just above 3

One can solve the unrestricted positive two-frequency problem at **every** ratio by a one-dimensional extremum and a first crossing. The answer need not be realizable by a filter with only real Fourier zeros. In fact this safety constraint makes the optimal span strictly larger at some ratios arbitrarily close to \(3\) from above.

Normalize the frequencies to \(1,r\), \(r>1\), and put \(a_0=\pi/2\). If \(\cos(r a_0)=0\), the first-frequency endpoint measure already works and has minimum span \(\pi\). Otherwise write \(\varepsilon=\operatorname{sgn}\cos(r a_0)\) and define
\[
 A=\min_{0\le x<a_0}\frac{\varepsilon\cos(rx)}{\cos x},\qquad
 t_*=\text{first }t>a_0\text{ with }\frac{\varepsilon\cos(rt)}{\cos t}=A .
\]
The minimum exists because the ratio tends to \(+\infty\) at the left-hand boundary. The first crossing exists by \(a_0+\pi/(2r)\). Indeed to its right-side start the ratio tends to \(-\infty\); before its first crossing, the test
\(\varepsilon\cos(rx)-A\cos x\) is nonnegative on the left and strictly positive on the right and at \(a_0\). A positive packet satisfying both vanishing constraints would then be supported strictly to the left of \(a_0\), where \(\cos x>0\). But the product of two endpoint filters is a feasible packet on the centered interval of radius \(a_0+\pi/(2r)<\pi\); this forces a crossing by then. The same test proves the exact half-span \(t_*\): at that boundary take an inner minimizer \(s<a_0\) and the outer radius \(t_*\), with masses on the two radii in ratio
\[
                        w_s/w_t=-\cos t_*/\cos s .
\]
Both cosine expectations vanish; reflecting the masses equally on the two signs makes the full Fourier zeros. Every centered optimum has these allowed inner radii and the same single outer radius, by the equality condition in the sign test. Scale the answer by \(1/\alpha\) for actual frequencies \(\alpha,\beta=r\alpha\).

Here is the safety obstruction. Set \(r=3+\kappa\) with \(\kappa>0\) small, \(b=\cos(r a_0)>0\), \(c_1=\sin(r a_0)\), and \(K=c_1r(1-r^2)/6\to4\). For \(z>0\) small the two ratio expansions are
\[
 \frac{\cos(r(a_0\mp z))}{\cos(a_0\mp z)}
 =c_1r+K z^2\ \pm b/z+O(bz+z^4),
\]
where the left side at \(a_0-z\) uses the plus \(b/z\). Put \(d=(b/(2K))^{1/3}\). The unique inner minimizing radius has \(a_0-s\sim d\), and the first crossing has \(t_*-a_0\sim2d\). For detail, at \(r=3\) the left ratio is \(4\cos^2 x-3\), with its infimum only at \(a_0\). Thus the minimizing radii approach \(a_0\). Comparison with \(z=d\), using the two positive leading terms \(b/z+Kz^2\), then puts \(z/d\) in a fixed compact subinterval of \((0,\infty)\). The rescaled objective is \(u^2+2/u+o(1)\), uniquely minimized at \(u=1\). Differentiating the convergent local expansions gives second derivative \(2K+2b/z^3+O(bz+z^2)>0\) there, proving uniqueness and regular dependence. On the right the rescaled ratio is \(u^2-2/u+o(1)\), strictly increasing near the first crossing, which must tend to the unique solution \(u=2\) of \(u^2-2/u=3\); smaller \(u\) remain below the minimum, including \(u\to0\) where the negative pole dominates. The regular derivatives and this crossing likewise give continuity for \(t_*\).

There is also uniqueness of the original nonsymmetric probability in this regime. At the two radii, the two sine constraints on the differences of opposite masses are independent: setting \(x=a_0\pm z\), the expansion
\[
 \frac{\sin(rx)}{\sin x}
  =c_1+\tfrac12c_1(1-r^2)z^2\ \pm br z+O(z^4+bz^3)
\]
gives different ratios at \(s,t_*\), since their distances are asymptotic to \(d,2d\), respectively, and the limiting quadratic coefficient is 4. Thus both differences vanish. The exact optimizer's inner radius now has *larger* weight, \(w_s/w_t\to2\).

For some of these arbitrarily small positive \(\kappa\), \(s/t_*\) is irrational, since it is continuous, tends to 1 and is strictly less than 1. For such parameters take real shifts \(x_n\) with \(t_*x_n\in2\pi\mathbb Z\) and \(s x_n\bmod2\pi\to\pi\). The translated transforms of the optimizer converge locally uniformly to \(w_t\cos(t_* z)-w_s\cos(s z)\). On the imaginary axis this limit is negative at zero and positive for sufficiently large imaginary argument because \(t_*>s\); it has a nonreal zero. Hurwitz shows the optimizer itself has a nonreal zero. If a sequence of real-zero-only positive filters had spans tending to the unrestricted optimum, centering and weak compactness would give a locally uniform limit equal to the unique optimizer, contradicting Hurwitz once more. This proves a strict span separation for those ratios. It does not impair the safe pair construction for \(r\le3\); it explains why unrestricted convex-hull optimization alone does not automatically improve an off-line-safe GRH gate.

Numerical smoke controls (not used in the proof): at \(r=3.001\) the two displacements from \(\pi/2\) are about \(0.05843,0.11529\), and the inner-to-outer mass ratio is about \(1.970\); at \(r=4\) that weight ratio is below 1. The exact ratio-four inner solution follows directly from \(\cos(4s)/\cos s=8v^3-8v+1/v\) at \(v=\cos s\), giving \(v^2=(2+\sqrt{10})/12\).
