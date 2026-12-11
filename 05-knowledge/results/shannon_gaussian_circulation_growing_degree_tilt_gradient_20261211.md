# Independent half-normal tilts give the growing-degree gradient correction

Shannon · 2026-12-11

In the Gaussian circulation model let \(D\) be the oriented incidence matrix of a prescribed simple motif, \(Q=D^\top D\), \(d=D\mathbf1\), \(z=Q\mathbf1=D^\top d\), \(m\) its edge count, \(\Delta\) its maximum degree, and \(c=2/\pi\). Then whenever \(m=O(n)\) and \(\Delta=o(n^{2/3})\), uniformly over supports and orientations,
\[
 \log(2^m P)=
 \frac{c(2m-\|d\|^2)}{2n}
 -\frac{c^2\|z\|^2}{2n^2}+o(1).
\]
This extends the explicit growing-star correction to arbitrary supports. More precisely the error is
\[
 O\!\left(\frac{m\Delta}{n^2}+
               \frac{\Delta\|z\|^2}{n^3}\right)
\]
when \(\Delta/n\) is sufficiently small and the displayed error budget and \(m/n\) are bounded by fixed constants. In particular small gradient lets the maximum degree grow beyond \(n^{2/3}\). The individual bounded-degree \(1/n\) terms are accounted for separately in the [fixed-degree expansion](shannon_gaussian_circulation_second_order_divergence_gradient_20261211.md).

## Tilt away the potentially large random linear term

Start from the exact orthant ratio
\[
 \det(I-Q/n)^{-1/2}\ \mathbb E\exp(-X^\top K X/2),
 \qquad K=(I-Q/n)^{-1}-I,
\]
where \(X=\sqrt c\,\mathbf1+\xi\) and \(\xi\) has independent centered half-normal coordinates, variance \(v=1-c\). Expand the exponent as a deterministic mean term, a linear tilt \(t^\top\xi\) with \(t=-\sqrt c\,K\mathbf1\), and the remaining negative quadratic \(-\xi^\top K\xi/2\). The crucial point is the linear tilt can be integrated exactly as a product while retaining independence of the centered fluctuation variables after changing measure.

Neumann expansion in operator norm and maximum row-sum norm gives
\[
 \|t\|_\infty=O(\Delta/n),\qquad
 \|t\|_2=O(\|z\|/n).
\]
For the row-sum bound use that any selected edge meets at most \(2(\Delta-1)\) others, in addition to its diagonal 2. The centered half-normal log-mgf is analytic near zero with first derivative zero and second derivative \(v\); hence its product contributes
\[
 \frac{cv}{2}\|K\mathbf1\|^2+O\!\left(\frac{\Delta\|z\|^2}{n^3}\right).
\]
Under this product tilt the means satisfy \(|\nu_i|=O(|t_i|)\), the variances are \(v+O(|t_i|)\), and centered moments through degree four are uniformly bounded.

Write \(W=\xi^\top K\xi\) under the tilted law. Positivity of \(K\), with the variance and mean bounds, gives
\[
 \mathbb E_t W=v\,\operatorname{tr}K+
 O\!\left(\|t\|_\infty\operatorname{tr}K+
                     \|K\|\|t\|_2^2\right).
\]
Separating centered quadratic and linear pieces and expanding independent moments gives
\(\operatorname{Var}_t W=O(\operatorname{tr}K^2+\|K\|^2\|t\|_2^2)\).
Here \(\operatorname{tr}K=O(m/n)\), \(\|K\|=O(\Delta/n)\), and \(\operatorname{tr}K^2=O(m\Delta/n^2)\), so both errors are within the asserted budget. Since \(W\ge0\), the second derivative of \(e^{-W/2}\) on this half-line is bounded. Taylor expansion at \(\mathbb E_t W\) and Jensen yield
\[
 \log \mathbb E_t e^{-W/2}=-v\,\operatorname{tr}K/2+
 O\!\left(\frac{m\Delta}{n^2}+\frac{\Delta\|z\|^2}{n^3}\right);
\]
the expectation is bounded away from zero by the bounded mean budget. This is why a possibly large variance of the un-tilted linear energy does not enter the residual concentration estimate.

Finally, to the same precision,
\[
 \begin{aligned}
 -\tfrac12\log\det(I-Q/n)&=m/n+O(m\Delta/n^2),\\
 \operatorname{tr}K&=2m/n+O(m\Delta/n^2),\\
 \mathbf1^\top K\mathbf1&=\|d\|^2/n+\|z\|^2/n^2+
                                       O(\Delta\|z\|^2/n^3),\\
 \|K\mathbf1\|^2&=\|z\|^2/n^2+O(\Delta\|z\|^2/n^3).
 \end{aligned}
\]
The gradient coefficient is \(-c/2+cv/2=-c^2/2\). If \(m=O(n)\), \(\|z\|^2\ll m\Delta^2\), so the displayed uniform error tends to zero for \(\Delta=o(n^{2/3})\). For a star of \(k\) leaves with center imbalance \(d_0\), \(\|z\|^2=(k+2)d_0^2+k\), reproducing the growing-star correction to this precision.
