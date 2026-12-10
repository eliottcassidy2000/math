# Gaussian time-arrow measurements read only the centered clock norm

2026-12-10. Complements the [uniform-noise geometry](dickman_noisy_time_arrow_exact_geometric_constant_20261210.md) and [its endpoint midrange decoding](dickman_noisy_clock_midpoint_redundancy_and_endpoint_replication_20261210.md). The contrasted replication laws \(n^{-\theta}\) and \(n^{-\theta/2}\) come from the noise model, not from a change of arithmetic clock.

Let \(s=(s_1,\ldots,s_n)\) be fixed normalized observation times in \([0,L]\), with at least two distinct, and \(w=s-\bar s\,\mathbf1\). Use independent centered Gaussian noises of standard deviation \(\sigma=d^A\), fixed \(A>1\), on the stationary Dickman heights at times \(d s_i\). Then the equal-prior Bayes error for time reversal satisfies
\[
 e_\sigma(d)\sim
 \kappa_\theta\,\mathbb E[(G_+)^\theta]\,
       \frac{(\sigma/d)^\theta}{\|s-\bar s\mathbf1\|_2^\theta},
 \qquad G\sim N(0,1),\quad
 \kappa_\theta=e^{-\gamma\theta}/\Gamma(1+\theta).
\]
For two views at span \(L\) and original tilt, the coefficient of \(\sigma/d\) is \(e^{-\gamma}/(L\sqrt\pi)\). At a fixed number \(n\) of readings and fixed span, the leading Gaussian error is minimized by splitting the views as evenly as possible between the endpoints. For large \(n\), after the low-noise limit, this gives error coefficient of order \(n^{-\theta/2}\). By contrast the [uniform endpoint repeats](dickman_noisy_clock_midpoint_redundancy_and_endpoint_replication_20261210.md) give order \(n^{-\theta}\) and use group midranges instead of linear centered contrasts.

## Nonzero jumps remain negligible under polynomial Gaussian precision

Truncate each standard Gaussian at \(K\sqrt{\log(1/d)}\), with constant \(K\) large depending on \(A,\theta,n\). The resulting observation laws differ in TV by \(o((\sigma/d)^\theta)\). Truncated physical noise is \(o(d)\). As in the bounded-noise case, a common observation that admits a jump on any edge in either explanation must have some height \(\gg1/d\), by adding the nonnegative forward and backward innovations on that edge. Stationary upper tail bounds make that overlap exponentially negligible. We can therefore compute Bayes error of the all-no-jump component with the original Gaussians, since its truncated versus untruncated error changes by at most the same TV discrepancy. The component has mass tending to one.

## The two-ray Gaussian experiment

On the no-jump event the observations are \(X v_F+\sigma G_n\) or \(X v_R+\sigma G_n\), with \(X\) the stationary shot-noise height and
\(v_{F,i}=e^{-ds_i}\), \(v_{R,i}=e^{-d(L-s_i)}\).
Their difference after normalizing the two directions is
\[
 \frac{v_R}{\|v_R\|_2}-\frac{v_F}{\|v_F\|_2}
 = \frac{2d}{\sqrt n}\,w+O(d^2).
\]
Project onto the two-plane spanned by the directions; the orthogonal Gaussian noise is common and independent. Choose orthogonal bisector and separation axes in that plane. Divide readings on the bisector by \(\lambda=\sigma/d\), on the separation axis by \(\sigma\), and write \(X=\lambda u\). In the limit the bisector reveals \(\sqrt n\,u\) with vanishing noise, and the separation coordinate is standard Gaussian with mean \(\pm u\|w\|_2\). Thus the conditional error is \(\Phi(-u\|w\|_2)\).

For the lower bound on Bayes error truncate \(u\) to a compact interval. There its prior density divided by \(\lambda^\theta\) is exactly \(\kappa_\theta\theta u^{\theta-1}\). In bisector/separation coordinates the two noise variables are independent; the bisector direction is a Gaussian approximate identity and the separation means converge uniformly on the truncated interval. After truncating away a small neighborhood of \(u=0\) (whose scaled mass tends to zero uniformly), this gives \(L^1\) convergence to the stated reveal experiment for both directions. Dropping the truncation by monotonicity of the overlap adds the whole limiting integral as a lower bound.

For the matching upper bound use the sign of the observed separation coordinate for the entire no-jump mixture. Given \(u\), each hypothesis has separation mean of the correct sign with magnitude \(c_F(d)u\) or \(c_R(d)u\), both coefficients tending to \(\|w\|_2>0\). Thus it errs with probability bounded by \(\Phi(-c u)\) uniformly for some \(c>0\). The aggregate error from \(X>1\) is negligible by this bound, and the exact small-\(X\) law and dominated convergence give the leading coefficient
\[
 \kappa_\theta\theta\int_0^\infty u^{\theta-1}\Phi(-u\|w\|_2)\,du
 =\kappa_\theta\|w\|_2^{-\theta}\mathbb E[G_+^\theta].
\]
The lower and upper bounds match. Maximizing \(\|w\|_2^2=n^{-1}\sum_{i<j}(s_i-s_j)^2\) over the allowed times is convex in each individual coordinate, so endpoints maximize it. With \(r\) at one endpoint and \(n-r\) at the other it equals \(L^2r(n-r)/n\), maximized by the balanced split.
