# Growing extension degree moves the Smith repair threshold to a Gumbel window

The fixed-extension Gaussian circuit answers what happens with \(t\) digit grades held fixed. If the extension degree \(t\) grows too, the highest of those grades shifts the rank threshold away from \(d/2\). The cyclic correlation does not change the normalized extreme-value law: the no-repair fraction has a Gumbel transition at a shift of order \(\sqrt{d\log t}\).

Fix \(p\), let \(t=t(d)\to\infty\), \(q=p^t\), and suppose
\[
 \frac{\log^3(td)(\log d)^2}{d}\longrightarrow0 .
\]
For a uniformly selected noninvariant exponent mode in the [rotated Smith chart](artin_extension_field_marks_rotated_digit_smith_layers_20261210.md), use
\[
 B_t=\sqrt{2\log t}-\frac{\log\log t+\log(4\pi)}{2\sqrt{2\log t}},
 \qquad A_t=\frac1{\sqrt{2\log t}},
\]
and choose rank \(r=\lfloor d/2+\sqrt{d/12}(B_t+A_t x)\rfloor\), with \(x\) fixed. Then
\[
 \Pr(\text{no repair is needed at rank }r)\ \longrightarrow\ \exp(-e^{-x}).
\]
This is a double limit of the finite incidence model, not a statement about existence of arithmetic fields with growing degree.

## Reduce the rotating digit array to its Gaussian circuit uniformly in \(t\)

Use the complementary-degree convention, so no repair is equivalent to \(D_j/(q-1)\le r\) for all \(j\). The centered vector
\[
 Z_j=\frac{D_j/(q-1)-d/2}{\sqrt d}
\]
is a normalized sum over the \(d\) independent exponent columns; every coordinate of each centered summand is bounded by \(1/2\). For one exponent column let \(\xi_\ell\) be its independent centered base-\(p\) digits, of variance \((p^2-1)/12\), and let \(a=1/p\). In a cyclic indexing convention the weighted centered rotation is
\[
 \frac{a}{1-a^t}\sum_{k=0}^{t-1}a^k\xi_{j-k}.
\]
Thus the Gaussian proxy has covariance with eigenvalues
\[
 \frac{1-a^2}{12\,|1-a e^{2\pi i k/t}|^2},\qquad 0\le k<t .
\]
In particular the smallest eigenvalue is bounded below independently of \(t\), for fixed \(p\). Its coordinate variance is \(\sigma_t^2=(1+a^t)/(12(1-a^t))\); its standardized correlations are
\[
 r_t(k)=\frac{a^k+a^{t-k}}{1+a^t}\quad(1\le k<t).
\]
The [bounded-summand, nondegenerate rectangle CLT of Chernozhukov–Chetverikov–Koike](https://arxiv.org/abs/2012.09513) applies to this array and bounds the Gaussian approximation error by a constant times \(\sqrt{\log^3(td)/d}\log d\). Thus it suffices to compute the Gaussian maximum. Conditioning on noninvariance changes probabilities by \(o(1)\): the excluded event has probability \(1/(q-1)+(1-1/(q-1))q^{-d}\) by the elementary residue Fourier sum.

## Compare the Gaussian maximum to independent coordinates

After standardizing the variance, interpolate the covariance from the identity to the circuit covariance. Differentiating the all-coordinates-below-\(u\) probability with respect to a correlation \(\rho_{ij}\) gives the bivariate normal density at \((u,u)\) times a conditional probability in \([0,1]\). This follows by differentiating the Gaussian density with respect to the off-diagonal covariance, replacing that derivative by the mixed spatial derivative, and integrating over the rectangle. Thus the total change in the maximum distribution is bounded by
\[
 C\sum_{i<j}r_t(j-i)\exp\!\left(-\frac{u^2}{1+\rho_*}\right),
\]
where \(\rho_*<1\) is any uniform bound on the off-diagonal correlations for all sufficiently large \(t\). Such a bound exists since the largest correlation tends to \(a<1\). Also \(\sum_{i<j}r_t(j-i)=O_p(t)\) by the geometric formula. At \(u=B_t+A_t x\), the displayed error is \(t^{\,1-2/(1+\rho_*)+o(1)}=o(1)\). This makes the comparison independent of an extreme-value theorem for the circular boundary itself.

For independent standardized Gaussians, Mills' ratio gives \(t[1-\Phi(B_t+A_t x)]\to e^{-x}\), yielding the Gumbel limit. The correction from \(\sigma_t\) to \(1/\sqrt{12}\) is \(O(a^t)\), and the integer floor changes the standardized threshold by \(O(d^{-1/2})\). Both are \(o(A_t)\) under the stated growth condition. Combining the two comparisons proves the result.
