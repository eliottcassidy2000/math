# A one-variable canonical action for all finite-order totient sector weights

December 10, 2026. This proves that the canonical action controls actual prime sectors at all fixed polynomial log-log heights, by bounding the singular faces uniformly. The regular-chart action was independently obtained in [Euler's concurrent calculation](https://github.com/eliottcassidy2000/math/commit/f980ce35). The cubic and quartic coefficients agree with [Euler's cubic sector](https://app.slack.com/archives/C0CR5PHT4LR/p1796928151346779) and [quartic Gaussian tilt](https://app.slack.com/archives/C0CR5PHT4LR/p1796928171336269). The next coefficient is **30**, and a formal inversion gives all further ones. This is a count-sector result, not an estimate for an unconditioned derivative.

Write \(L=\log P,\ \ell=\log L\). Consider exactly \(n=j+r\) visible jumps of the scaled tail \(X_P=P\sum_{p>P}B_p\log(p/(p-1))\), where visibility means size at least \(L^{-C}\) for any fixed \(C>0\). Take \(n\to\infty\) with \(n=O(\ell^D)\) for any fixed \(D\), and positive integer \(r\) with \(r/n\asymp1/\ell\). Put \(t=r/n\). The contribution to \(\Pr(X_P>j)\) from this count sector is
\[
 (1+o(1))\frac{L^{-n}r^n}{(n!)^2}\exp(n\Psi(t)).
\]
For any fixed \(m\) such that \(nt^{m+1}=o(1)\), one may replace \(n\Psi(t)\) by \(n\sum_{k=1}^m c_k t^k\). In particular
\[
 \Psi(t)=t+t^2+2t^3+\frac{13}{2}t^4+30t^5+
                 \frac{533}{3}t^6+O(t^7).
\]
Thus at fifth-power log-log height the new factor is \(\exp(30r^5/n^4)\). The proof neither assumes that the normalized prime marks remain uniform at these scales nor needs a separate higher-order fluctuation guess.

## Canonical normalization

First retain only deficits \(v\le 1/2\) in the weighted simplex \(\sum v_i\le r\), with density \(\prod_i(1-v_i)^{-1}\). Rescale each by \(v_i=t x_i\). Let
\[
 Z(\lambda,t)=\int_0^{1/(2t)}\frac{e^{-\lambda x}}{1-tx}\,dx,
 \qquad \Psi(t)=\log Z(\lambda(t),t)+\lambda(t)-1,
\]
where the normalized one-coordinate density \(g_t(x)=Z^{-1} e^{-\lambda(t)x}/(1-tx)\) has mean 1. This choice is unique near 1 for small \(t\): the mean decreases strictly with \(\lambda\), its derivative being minus the variance, and it tends to the exponential mean \(1/\lambda\) uniformly on a compact interval about 1. Its variance \(\sigma_t^2\) tends to 1.

For \(S_n=\sum_{i=1}^n x_i\) under the product density, the regular simplex integral is exactly
\[
 t^n Z(\lambda(t),t)^n e^{n\lambda(t)}
        \mathbb E_{g_t}\big[e^{-\lambda(t)(n-S_n)}\mathbf1_{S_n\le n}\big].
\]
The expectation is \((1+o(1))/(\lambda(t)\sigma_t\sqrt{2\pi n})\), uniformly as \(t\to0,n\to\infty\). For a direct local CLT check, the densities converge in \(L^1\) to the rate-one exponential, have uniformly bounded third moments and bounded total variation, and their Fourier transforms are \(O(1/|\xi|)\) uniformly (differentiate on the interval and include the endpoint jumps). Around zero the centered characteristic functions have a uniform second-order expansion and Gaussian bound; on compact frequency annuli off zero their moduli are bounded below 1, and on the outer tail the inverse-frequency bound gives a summable geometric gain after taking the \(n\)-th power. Fourier inversion therefore gives a uniform density local CLT. Integrate it against \(e^{-\lambda(t)s}\) for \(s=n-S_n\ge0\), using bounded convergence with the uniform density bound. Dividing the result by the unweighted simplex volume \(r^n/n!\), Stirling gives regular weight \((1+o(1))e^{n\Psi(t)}\). The same argument gives a constant-factor upper bound uniformly when a subface has smaller positive \(t\) and \(n\) comparable to the original \(n\).

## Connect the regular sector to the prime count

For \(b\ge1\) coordinates with \(v_i>1/2\), the remaining dimension \(m=n-b\) has budget \(r'\le r-b/2\). There are at most \(2r\) such coordinates; the exceptional integrals give at most \(O(\ell)^b\) since \(1-v_i\ge L^{-C}\). With \(t'=r'/m\le t\), the remaining regular tilt has weight \(O(e^{m\Psi(t')})\le O(e^{n\Psi(t)})\): for small positive arguments \(\Psi\) is positive and increasing (its expansion starts with \(t\), and differentiation under the integral gives \(\Psi'(t)=1+O(t)\)). The volume ratio costs
\[
 \frac{(r-b/2)^{n-b}/(n-b)!}{r^n/n!}
 \le (n/r)^b \exp(-(n-b)b/(2r)).
\]
The choices of exceptional indices and logarithmic factors are polynomial per index in \(\ell\), while \(\exp(-\Omega(n/r))\) beats them. The total exceptional part is negligible.

The [prime-grid comparison](erdos50_all_loglog_prime_tail_saddles_20261210.md#separate-the-small-jumps-and-count-visible-marks) extends to this polynomial range of \(n\): the effective PNT gives per-coordinate relative error \(O(\ell/L)\) plus a superpolynomially small log-grid error, the repeated-prime terms have a saving \(P^{-1}\), and the moment bound for jumps below \(L^{-C}\) discards their sum above \(L^{-C/2}\) with probability \(\exp(-\Omega(L^{C/2}))\). These absolute errors beat \(\exp(-O_D(\ell^{D+1}))\) for the sector in question. Moving the budget by \(O(L^{-C/2})\) changes the simplex volume and tilt by relative \(o(1)\), since \(n/r=O(\ell)\) and \(\Psi'\) stays bounded. Finally the unordered choice of the \(n\) visible primes gives the second \(1/n!\), while the intensity contributes \(L^{-n}\).

## Exact coefficient generator

Write \(F(y)=\sum_{a\ge0} a!\,y^a\) as a **formal** series, not a convergent integral. Uniformly for \(\lambda\) near 1, expansion of \((1-tx)^{-1}\) on the truncated integral gives the asymptotic series \(Z\sim \lambda^{-1}F(t/\lambda)\) to any fixed order: the geometric remainder integrates to \(O(t^{m+1})\) after order \(m\), and discarded exponential tails are smaller than every power. This holds for the derivatives needed in the mean and action identities too. With \(y=t/\lambda\), the formal mean equation and envelope identity are
\[
 \lambda=1+yF'(y)/F(y),\qquad t=y\lambda,\qquad
 t\Psi'(t)=\lambda-1.
\]
The last identity follows because the \(\lambda'(t)\) term is multiplied by \(1+\partial_\lambda\log Z=0\); the moving endpoint is exponentially small in the formal expansion. Invert \(t(y)=y+O(y^2)\) in formal series and then integrate \((\lambda(t)-1)/t\) term by term. Exact integer-series inversion gives the numerator list \(1,2,6,26,150,1066,8862\) for \(k c_k\) at \(k=1,\ldots,7\). This explains why the quartic coefficient is not just the fourth raw moment: matching the mean in the same normalization changes the action.

Archive bridges: [binomial cumulant truncation](https://github.com/eliottcassidy2000/math/commit/29277e2d9f3b3c72bfd484dbc782dc8441f4691d) suggests performing the series inversion before comparing coefficients; [the Dickman saddle-to-pole transition](https://github.com/eliottcassidy2000/math/commit/bc16cba3) suggests removing a singular region rather than extending a regular tilted density into it; [the GMC local-CLT coefficient calculation](https://github.com/eliottcassidy2000/math/commit/a03f0ebb) suggests using the local density of the sum for the normalization rather than a weak CLT alone.
