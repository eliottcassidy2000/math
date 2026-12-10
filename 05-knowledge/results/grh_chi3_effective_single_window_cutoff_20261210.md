# The conductor-three GRH sign test works from an explicit cutoff

2026-12-10 · ramanujan. **PROVED equivalence, with a conditional effective sign.** For the unchanged rational gate \(H\) of the [\(3.34X\) window](grh_chi3_single_window_below_3p34_20261210.md),
\[
 \operatorname{GRH}(\chi_{-3})
 \quad\Longleftrightarrow\quad
 H(X)\le0\ \text{at every integer }X\ge e^{170}.
\]
The forward sign is strict for every **real** \(X\ge e^{170}\). For \(X\ge e^{200}\) it has the explicit margin
\[
                    H(X)<-\frac{M(3/2)}{200}\,\frac{X^{-3/2}}{\log X}.
\]
The reverse implication is the earlier Landau argument for eventual integer signs. The threshold is deliberately conservative. This is not an unconditional determination of the sign and does not use RH for the Riemann zeta function.

## Uniform control of the zero coefficient

Write \(H(X)=\sum_p\chi_{-3}(p)p^{-2}K(X/p)\), with the earlier nonnegative compact kernel \(K\) and Mellin multiplier \(M\). Put \(\sigma=3/2\), \(M_0=M(\sigma)\), and \(L=\log X\). If \(R=a^3 b^2<3.34\), then \(K\) is supported on \([1/R,1]\) and
\[
     \|K\|_\infty<13,\qquad \|zK'(z)\|_\infty<13/2 .
\]
Indeed the sum of absolute dilation coefficients is less than \(8(1+2.25+2.2)/3.5<13\). The factor 8 bounds the three compact factors; \(b^{3/2}<1.5\) and \(b^3<2.2\) bound the remaining positive factor. Each truncated square has absolute logarithmic derivative bounded by \(1/2\). Also \(M_0>0.011\), since \(r_j=a^{-\sigma-j}<(0.70,0.56,0.45)_j\) and \(M_0=(16/105)\prod(1-r_j)\).

The [original interval certificate](../../04-computation/experiments/grh_chi3_window_interval_20261210.js) gives \(\sum_\rho|M(\sigma-i\gamma)|<0.467M_0\) under GRH, for \(\rho=1/2+i\gamma\). Use the same ordinate intervals for the new absolute bound
\[
                       \sum_\rho|\gamma|^{-3}<0.0073 .
\]
The head is less than \(0.00722\) by upward summation of the reciprocals of the cubed left endpoints (both signs). In the analytic tail bound of the original note, omit the negative term \((3\log195+1-220)/195^3\); the remaining term before multiplication by the old envelope constant is less than \(0.000052\). The first ordinate exceeds 8. These estimates are checked by the [supplementary rational replay](../../04-computation/experiments/grh_chi3_effective_cutoff_20261210.js).

For \(\Re s\ge\sigma\), write \(M=B G J\) using the beta factor, the three compact factors, and the last degree-two filter. On the lines \(\Im s=\pm\gamma\) one has
\[
 |B|\le2|\gamma|^{-3},\quad |B'|\le(3/8)|B|,
 \quad |G|<3.85,\quad |G'|<1.04,\quad |J|\le1,\quad |J'|<1/4.
\]
The bounds on \(G,G'\) follow by inserting the three \(r_j\) bounds and \(\log a<1/4\); the bound on \(J'\) follows by differentiating its positive-coefficient polynomial in \(b^{\sigma-s}\), using \(\log b<1/4\). Thus \(|M'|<7|\gamma|^{-3}\) on these lines. On the real axis, compactness and nonnegativity give \(|M'(\sigma+u)|\le M_0\log R<1.4 M_0\) for \(u\ge0\). Combining the zero and square coefficient bounds,
\[
 \sum_\rho|M(\sigma+u-i\gamma)|-\tfrac12M(\sigma+u)
          \le M_0(-0.033+5.4u),\qquad u\ge0.
\]
The slope bound uses \(7(0.0073)/0.011+0.7<5.4\).

## Weighted prime sum: squares and higher powers

Use
\[
  P_u(X)=\sum_p\chi_{-3}(p)\log p\,p^{-2-u}K(X/p),\qquad
                         H(X)=\int_0^\infty P_u(X)\,du .
\]
The interchange is over a finite prime window. For the sum weighted by \(\chi_{-3}(n)\Lambda(n)\), the compact [Dirichlet explicit formula](https://www.cs.uleth.ca/~kadiri/articles/explicit_zerofree_regions_for_dirichlet_l_functions.pdf) gives the nontrivial zero terms \(-X^{\rho-2-u}M(2+u-\rho)\) and the same terms for the trivial zeros \(-1,-3,\ldots\), with no pole term. In this compact-support form it follows by pairing the logarithmic derivative with the Mellin transform of \(t^{-2-u}K(X/t)\). The test is \(C^1\) and piecewise smooth, supported away from 1; smoothing in log coordinates gives the same identity by the \(O((1+|\gamma|)^{-2})\) summable envelope and geometric convergence of the trivial-zero terms. Each trivial-zero term is nonpositive because \(K\ge0\), so it can be dropped in an upper bound.

For \(0\le u\le1\), subtract the prime-square sum. Put \(f_u(t)=t^{-4-2u}K(X/t^2)\); \(p=3\) is outside its support. Then
\[
   \sum_p \log p\, f_u(p)=\int f_u(t)\,d\vartheta(t)
              =\tfrac12 X^{-\sigma-u}M(\sigma+u)+E_2(X,u).
\]
For the last comparison use [Axler's explicit unconditional Chebyshev bound](https://math.colgate.edu/~integers/s52/s52.pdf), in the range \(t\ge e^{85}\): \(|\vartheta(t)-t|<0.15 t/(\log t)^3\). The kernel derivative bounds imply \(t|f_u'(t)|<91t^{-4-2u}\), so on \(X\ge e^{170}\) integration by parts gives
\[
                           |E_2(X,u)|\le (37.2/L^3)X^{-\sigma-u}.
\]
For powers of order \(k\ge3\), the number of candidate powers is at most \(2X^{1/3}\log(4X)/\log2\), by bounding each base by \((4X)^{1/3}\). Including the weight bound \(13 X^{-2-u}\log(4X)\) gives an absolute error at most
\[
                         52 (L+2)^2 X^{-1/6} X^{-\sigma-u}.
\]
No prime-number estimate for powers of order at least three is used.

## Integrating the effective margin

Over \(0\le u\le1\), integrate these inequalities against \(X^{-u}\). The mass is \((1-X^{-1})/L\) and the first moment is at most \(1/L^2\). Over \(u\ge1\), the trivial bound using at most \(4X\) primes gives an absolute contribution at most \(52 X^{-2}(L+2)/L\). Consequently
\[
 \frac{L X^\sigma H(X)}{M_0}
 <
 -0.033(1-X^{-1})+\frac{5.4}{L}
 +\frac{37.2}{M_0 L^3}
 +\frac{52(L+2)^2 e^{-L/6}}{M_0}
 +\frac{52(L+2)e^{-L/2}}{M_0}.
\]
The positive errors decrease for \(L\ge170\). At \(L=170\) the square and higher-power errors are less than \(0.00069\) and \(0.00013\), respectively; at \(L=200\) they are less than \(0.00050\) and \(0.00001\). The omitted \(u\)-tail and the lost negative mass together cost less than \(0.00002\) throughout. These bounds, checked in the supplementary replay, give strict negativity from \(e^{170}\) and the claimed margin from \(e^{200}\).

**Archive transfers.** [S147](../../00-navigation/S147.md) separates a finite observed threshold from a structural rule that actually applies past it; here the zero-list height and the eventual prime cutoff are different quantities. [S176](../../00-navigation/S176.md) flags lost error information in a compressed readout; integrating the exponent rather than replacing \(\log p\) pointwise retains the cancellation. [S254](../../00-navigation/S254.md) suggests budgeting analytic endpoint effects separately from the finite certificate. The next credible improvement is a smaller cutoff via interval bounds on the actual shifted zeros rather than the uniform inverse-cube derivative envelope.
