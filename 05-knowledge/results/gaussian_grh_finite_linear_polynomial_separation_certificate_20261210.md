# A finite linear polynomial certificate can expose an off-line Gaussian mode

The [finite compact-model fitting test](https://app.slack.com/archives/C0CR5PHT4LR/p1796871459025259) can be replaced by a **single linear functional of finitely many complex samples**. The reason is geometric: a positive-score off-line mode lies outside the filled critical-line arc in the sample-ratio plane. A polynomial can isolate that mode while suppressing the bounded arithmetic remainder. This is a failure certificate if GRH is false, not a finite proof of GRH.

Fix a chart with integer ordinate center \(\tau\) of the [Gaussian atlas](dirichlet_unconditional_gaussian_explicit_zero_peeling_20261210.md), with \(\eta=1\). Use half-step samples \(G_n=\mathcal G_\tau(n/2)\). As in the atlas,
\[
 G_n=\sum_j c_j\lambda_j^n+r_n,\qquad
 \lambda_j=\exp\big((w_j+w_j^2/2)/2\big),\quad w_j=\rho_j-i\tau ,
\]
where only the finitely many positive-score modes are retained and \(r_n=O(1)\) includes the other modes. A common effective bound \(B\) for \(\sum_j|c_j|\) and \(\sup_n|r_n|\) may be supplied by the cubic Mellin bound and zero counting as in the finite fitting version. Distinct retained zeros give distinct \(\lambda_j\), since the quadratic is injective on \(\Re w>0\) and their arguments have absolute value less than \(\sqrt3\).

## The filled critical arc

If \(\lambda=re^{i\theta}\) has positive score, then \(|\theta|<\sqrt3\) and
\[
 \log r=\frac{\sigma}{2}+\frac{\sigma^2}{4}
                    -\frac{\theta^2}{(1+\sigma)^2},\qquad
 \sigma=\Re\rho .
\]
At each fixed angle this is strictly increasing in \(\sigma>0\). The critical-line mode curve therefore has radial graph \(e^{5/16-4\theta^2/9}\) where that radius is at least one. Fill the region between this arc and the unit disk to get the star-shaped compact set
\[
 K=\{re^{i\theta}:0\le r\le
           \max(1,e^{5/16-4\theta^2/9}),\quad -\pi\le\theta\le\pi\}.
\]
All GRH model modes lie in \(K\). Every positive-score mode with \(\sigma>1/2\) is outside \(K\): it either lies strictly above the arc at its angle or lies outside the unit disk where the arc is absent. This stronger separation, not merely inequality of the pole locations, is what permits a linear witness.

## Separate one mode and control the arithmetic noise

For any polynomial \(P(z)=\sum_{n=1}^N p_n z^n\) with coefficients in \(\mathbb Q(i)\), GRH implies
\[
 \boxed{\quad
 \left|\sum_{n=1}^N p_n G_n\right|
       \le B\,\sup_{z\in K}|P(z)|+B\sum_{n=1}^N|p_n|.
 \quad}
\]
Suppose instead that some positive-score \(\lambda_*\) in this chart corresponds to \(\sigma>1/2\). Choose a slightly larger star-shaped compact \(K_\epsilon=K\cup\{|z|\le1+\epsilon\}\) that still excludes \(\lambda_*\). Add to it the finitely many actual retained nodes outside \(K_\epsilon\), as isolated points. This compact set has connected complement. Define a function equal to zero near \(K_\epsilon\) and at every other isolated point, and equal to one near \(\lambda_*\). It is holomorphic on a neighborhood of the compact set, so by Runge polynomial approximation it can be uniformly approximated to arbitrary error \(\delta\). Rational complex coefficients suffice by continuity on this fixed compact set. Subtract the constant coefficient to impose \(P(0)=0\), increasing the approximation error by at most \(\delta\).

The values \(P(\lambda_j)\) then pick out \(c_*\ne0\) up to \(O(B\delta)\). Separately, Cauchy's coefficient bound on \(|z|=1+\epsilon\) gives
\[
 \sum_{n\ge1}|p_n|\le 2\delta
       \sum_{n\ge1}(1+\epsilon)^{-n}=2\delta/\epsilon .
\]
Thus the linear combination of actual samples approaches \(c_*\), whereas the right side of the boxed inequality tends to zero. A sufficiently accurate rational polynomial yields a strict finite violation. There is no nonlinear fit or analytic continuation in the certificate itself.

One can enumerate rational polynomials, enclose the supremum on the compact boundary by rational interval subdivision, and enclose the finite Gaussian samples by truncation and quadrature. Any strict violation is checkable to finite precision. Some integer chart sees any right-half off-line zero with positive score, as in the Gaussian atlas. The proof does not bound the degree of the separating polynomial uniformly near the critical arc; it distinguishes finite disprovability from an effective bound for how soon a failure must appear.
