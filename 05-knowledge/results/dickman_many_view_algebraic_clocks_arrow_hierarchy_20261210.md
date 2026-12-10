# Algebraic clocks yield a sharp many-view time-arrow hierarchy

2026-12-10. Generalizes the [three-view Pell clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796894890894859) to a fixed arbitrary number of views. The classical Vandermonde/companion determinant supplies precisely the many-direction substitute for the Pell norm. This is a statement about exact observations of the stationary unit-jump Dickman path, not noisy readings.

Let \(\alpha>1\) be a real algebraic integer of degree \(m+1\), \(m\ge1\), and take \(m+2\) exact stationary Dickman heights with successive positive gaps
\[
 d,\ \alpha d,\ \alpha^2d,\ \ldots,\ \alpha^m d,\qquad d\downarrow0.
\]
Given equal prior odds of the forward process and its time reversal on this same marked clock, let \(e(d)\) be optimal wrong-arrow probability. For each fixed \(\alpha,m,\theta\),
\[
 -\log e(d)=\Theta_{\alpha,m,\theta}\!\left(
 d^{-\,2+1/(m+1)}\log(1/d)\right).
\]
For \(\alpha=\sqrt2\) this is Kaczynski's three-view exponent \(3/2\). Four views at gaps \(d,\alpha d,\alpha^2d\), with \(\alpha^3-\alpha-1=0\), give exponent \(5/3\). Taking a positive real root of \(T^{m+1}-2\) gives examples for every number of views; the exponent increases towards 2.

## The simultaneous approximation budget

There is \(c_\alpha>0\) such that for \(q\ge1\) and integers \(a_1,\ldots,a_m\),
\[
 \max_{1\le j\le m}|q\alpha^j-a_j|\ge c_\alpha q^{-1/m}.
\]
Indeed write \(v=(1,\alpha,\ldots,\alpha^m)^T\) and choose the integral companion action \(C\) with \(Cv=\alpha v\): shift the first \(m\) entries and use the minimal polynomial for the last. For \(u=(q,a_1,\ldots,a_m)^T\ne0\), the integer determinant of the columns \(u,Cu,\ldots,C^m u\) is nonzero. A rational dependence would be a nonzero polynomial of degree at most \(m\) annihilating \(u\); it is coprime to the irreducible minimal polynomial of \(C\), impossible by Bézout. Subtract \(\alpha^j u\) from column \(j\). The last \(m\) columns then have norm \(O_\alpha(\Delta)\), with \(\Delta\) the maximum in the display; if \(\Delta\le1\), the first has norm \(O(q)\). Thus \(1\ll_\alpha q\Delta^m\), and larger \(\Delta\) is harmless.

Conversely the pigeonhole proof of simultaneous Dirichlet approximation gives an integer \(1\le q\le L^m\) with \(\Delta\le L^{-1}\): bin the fractional parts of \(q(\alpha,\ldots,\alpha^m)\) into \(L^m\) cubes. With \(L=\lceil A d^{-1/(m+1)}\rceil\) and \(A\) large enough, the determinant lower bound forces \(q\asymp d^{-m/(m+1)}\) and the upper error satisfies \(\Delta\le c\,dq\) for any specified small fixed \(c>0\). This scale provides both the obstruction and the matching interior packet.

## Necessity for common support

In one gap \(h\), \(x_{\rm next}=e^{-h}x_{\rm prev}+S_h\); with \(n\) jumps the contribution \(S_h\) is supported on \([e^{-h}n,n]\). Zero jumps give an exact equality sheet. These sheets do not contribute to the common part of the two path laws: in the reverse explanation, any jump count \(>0\) has a continuous contribution, and zero jumps in both directions would require that height to be zero. Thus every edge of a common continuous packet has at least one jump in each direction. In particular adjacent heights have ratio in \([e^{-h},e^h]\).

Let \(q_j\) be the sum of the two directional jump counts on edge \(j\), with \(j=0,\ldots,m\) and \(h_j=\alpha^j d\). Then
\[
 e^{-h_j}q_j\le (1-e^{-h_j})(x_j+x_{j+1})\le q_j,\qquad
 q_j=2\alpha^j d\,x_0(1+O_{\alpha,m}(d)).
\]
Consequently \(\max_{j\ge1}|q_j-\alpha^j q_0|\ll d q_0\). The determinant bound forces \(q_0\gg d^{-m/(m+1)}\), so every common-support height is \(\gg d^{-2+1/(m+1)}\). The stationary height has upper tail \(\Pr(X>x)\le\exp(-c_\theta x\log x)\): use its Poisson exponential moment at parameter \(\tfrac12\log x\), bounding the log moment by \(O_\theta(\sqrt x)\). This gives the upper bound on wrong-arrow probability.

## Sufficient interior packet

Choose Dirichlet counts \(n_j\) as above with \(n_0=q\) and errors at most \(c\,dq\), and put all heights close to \(x=(q/2)\coth(d/2)\). Ask for \(n_j\) jumps on edge \(j\) in **each** of the two explanations. At the constant-height configuration, the required count at the midpoint of the edge's possible contribution interval is
\[
 2x\tanh(h_j/2)=q\alpha^j+O_{\alpha,m}(d^2q).
\]
The allowed error relative to that midpoint is a constant times \(h_j n_j\asymp dq\), so the chosen counts fit a fixed fraction away from both endpoints when \(c\) is small. This remains true in a product interval of radius \(c' d\) around the common height.

For either directed transition, conditional on \(n_j\) jumps the contributions are iid with density \(1/(h_j u)\) on \([e^{-h_j},1]\). At an interior target sum, hold the first \(n_j-1\) contributions within \(O(h_j/n_j)\) of the target average, leaving the last within the allowed interval. Together with the Poisson count probability this gives density at least \(\exp(-O(n_j\log(n_j/d)))\). The stationary density at these starts is at least \(\exp(-O_\theta(x\log x))\): take a Poisson number \(n\asymp x\) of jumps in the past unit interval, with their average strictly inside \([e^{-1},1]\), and use the same construction while keeping the independent earlier contribution bounded. This lower bound is uniform in the small product interval. Its volume costs only a power of \(d\), and the combined jump packet cost is smaller in the exponent than \(x\log x\) because \(n_j\asymp dx\). Integrating the smaller of the two path densities on this common packet proves the matching lower bound. Thus the improvement from adding views is an actual simultaneous arithmetic constraint, not a consequence of having more entries in a pairwise covariance matrix.
