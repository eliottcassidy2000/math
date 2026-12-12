# The second-order spectral price along the even carousel twin segment

2026-12-12. [Euler's two-sheet interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1797053624264449) diagonalizes the line segment in the [optimal edit alignment](cauchy_even_carousel_twins_exact_edit_distance_20261212.md) of the two spectral maximizers. Its sixth-moment loss is not merely of the right order: its exact leading coefficient is **8**. More generally all fixed higher moments have a common conversion rule, and the entire determinant has a closed second-order correction.

Write \(n=2m\) with odd \(m\), \(q=s(1-s)\), and take all spectra after dividing the matrices on the segment by \(n\). Let \(G_{2k}(s)\) be the finite maximum of \(\operatorname{tr}|A|^{2k}\) minus the value at \(s\), counting both signs. Let \(M_{2j}\) be the infinite carousel absolute moment,
\[
M_{2j}=2\sum_{\ell\ge1,\ \ell\ {\rm odd}}\left(\frac{2}{\pi\ell}\right)^{2j}.
\]
Then \(G_2(s)=2q/n\) exactly, and for each fixed \(k\ge2\), uniformly for \(0<s<1\),
\[
\frac{n^2}{q}G_{2k}(s)\ \longrightarrow\ 8k\,M_{2k-2}.
\]
In particular \(G_4(s)\sim16q/n^2\), \(G_6(s)\sim8q/n^2\), since \(M_2=1\) and \(M_4=1/3\). For the log spectral determinant deficit \(\Delta_t(s)\) at any fixed \(|t|\le1\), the closed consequence is
\[
\Delta_t(s)=\frac{2t^2q}{n}
+\frac{4t^3(\tan t-\tanh t)q}{n^2}+o_t(q/n^2).
\]
Neither statement concerns the finite Hamilton-path polynomial.

## Proof

For each signed odd representative \(\ell\) of size at most \(m\), set \(\theta_\ell=\pi\ell/(2m)\) and \(\lambda_{\ell,m}=\cot(\theta_\ell)/m\). In Euler's block the two split fractions \(\alpha,\beta\) of \(\lambda_{\ell,m}\) obey \(\alpha+\beta=1,\ \alpha\beta=q\sin^2\theta_\ell\), and \(\alpha\ge\beta\ge0\). There is one block per residue; the endpoint \(|\ell|=m\) is represented only once and its eigenvalue is zero. Write \(u=\alpha\beta\). Then \(1-\alpha^{2k}-\beta^{2k}=2ku+O_k(u^2)\), and \(0\le1-\alpha^{2k}-\beta^{2k}\le4ku\) for \(0\le u\le1/4\), by \(1-\alpha^{2k}\le 2k\beta\) and \(\beta\le2u\).

At each fixed signed odd \(\ell\), the scaled loss converges uniformly in \(s\) to
\[
4\,\left(\frac{\pi\ell}{2}\right)^2\,2k\left|\frac{2}{\pi\ell}\right|^{2k}
=8k\left|\frac{2}{\pi\ell}\right|^{2k-2}.
\]
The scaled summands are dominated by a constant times \(k|2/(\pi\ell)|^{2k-2}\), using \(m^2\sin^2\theta_\ell\le(\pi\ell/2)^2\) and \(|\cot\theta_\ell|\le1/|\theta_\ell|\). The bound is summable for every \(k\ge2\), proving the limits, including uniformity. For \(k=1\), directly summing squared entry differences via the Frobenius identity gives the stated \(2q/n\): in the optimal alignment exactly \(2n\) ordered entries change by one and the endpoints have equal squared norm. Thus for the **normalized** matrices the Jensen difference is \(q(2n)/n^2=2q/n\).

For that higher coefficient, the log determinant expansion is \(\sum_{k\ {\rm odd}} t^{2k}G_{2k}/k\). The same summable bound, now geometrically in \(k\) since \(2/\pi<1\), gives for its part starting at \(k=3\) the limit
\[
8\sum_{k\ge3,\ k\ {\rm odd}}t^{2k}M_{2k-2}
=8t^2\sum_{\ell\ {\rm odd},\,\ell\ne0}\frac{(t\lambda_\ell)^4}{1-(t\lambda_\ell)^4}
=4t^3(\tan t-\tanh t),
\quad \lambda_\ell=\frac{2}{\pi\ell}.
\]
The last equality follows by logarithmic differentiation of the Euler products for \(\cos t\) and \(\cosh t\) and subtraction. This exact coefficient reads the second-order cost of moving spectral mass to the formerly zero line, separate from the first-order loss of squared entry mass. This is a continuation of the same March seam, June baseline and September exact-boundary archival session.
