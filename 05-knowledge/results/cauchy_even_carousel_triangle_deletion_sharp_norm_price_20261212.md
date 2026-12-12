# Exact leading norm price of a consecutive-projective triangle deletion

2026-12-12. [Euler's construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797053452996159) deletes disjoint directed triangles from the antipodal-zero carousel using three consecutive **projective** slots. Its unchanged top-mode estimate upper-bounds the defect. [Heraclitus's one-edge calculation](heraclitus_skew_norm_one_weakened_edge_exact_price_20261212.md) shows why the vector's response matters on this scale. For any fixed number \(h\) of Euler's deletions, the exact leading norm price, including the response, is
\[
2\cot(\pi/n)-\|A\|=\frac{12\pi h}{n^2}+O_h\!\left(\frac{\log n}{n^3}\right)
\]
as even \(n\to\infty\). Different chosen triangles may occupy the two different sheets of the same projective triple, as long as the deleted triangles have disjoint vertices. This is a price for a specified family, not the optimal price of \(3h\) deficient rows over all balanced fields.

Work in the signed doubled-transitive chart of the carousel. Conjugation by the sheet signs turns the antipodal field into \(T_{n/2}\otimes J_2\). A directed triangle on alternating sheets becomes the transitive sign pattern on its three consecutive projective slots. Thus after switching, the perturbation consists of \(h\) disjoint negative transitive triples. Write \(H\) for the Hermitian multiple of the original skew field, with sign chosen so the unit top vector \(f\) has consecutive projective phase increment \(\theta=2\pi/n\). Use \(D\) for the Hermitian perturbation and \(\lambda=2\cot(\pi/n)\). Since the original carousel is circulant before switching, take a full orthonormal eigenbasis all of whose coordinates have magnitude \(1/\sqrt n\), then carry it through the chart. The top positive eigenvalue is simple, its gap to the second positive eigenvalue is \(\gg n\), and the sum of the magnitudes of all original eigenvalues is \(O(n\log n)\) by the cotangent spectrum. Disjointness gives \(\|D\|\le\sqrt3\) and \(Df\) is supported on \(3h\) coordinates.

The exact first-order contribution is
\[
f^*Df=-\frac{2h}{n}(2\sin\theta+\sin2\theta)
     =-\frac{16\pi h}{n^2}+O_h(n^{-4}).
\]
On each triple, the unscaled magnitudes in \(Df\) are \(|e^{i\theta}+e^{2i\theta}|\), \(|e^{2i\theta}-1|\), and \(|1+e^{i\theta}|\), hence
\[
\|Df\|^2=\frac{h}{n}(8\cos^2(\theta/2)+4\sin^2\theta)=\frac{8h}{n}+O_h(n^{-3}).
\]
Let \(Q=I-ff^*\), \(w=QDf\), and \(R=(\lambda-QHQ)^{-1}\) on \(Q\). The eigenvalue \(\lambda'\) of \(H+D\) near \(\lambda\) is still the largest one, and also its norm since the spectrum of a Hermitian multiple of a real skew matrix is symmetric. Block elimination (the one-dimensional Schur complement) gives
\[
\lambda'-\lambda=f^*Df+w^*Rw+O(\|w\|^2/n^2).
\]
Indeed the two complementary resolvents at \(\lambda,\lambda'\) differ in operator norm by \(O(n^{-2})\), from the gap, \(\|D\|\le\sqrt3\) and \(|\lambda'-\lambda|\le\|D\|\). The displayed error is \(O_h(n^{-3})\).

For every nonleading eigenvector \(f_j\) with eigenvalue \(\mu_j\), flat coordinates and the support of \(Df\) give \(|f_j^*w|=|f_j^*Df|\le O_h(1/n)\). Also \(|(\lambda-\mu_j)^{-1}-\lambda^{-1}|\le O(|\mu_j|/n^2)\). Therefore
\[
w^*Rw =\lambda^{-1}\|w\|^2+O_h\!\left(\frac{\log n}{n^3}\right)
=\frac{4\pi h}{n^2}+O_h\!\left(\frac{\log n}{n^3}\right).
\]
Adding the terms gives the claimed price. The vector correction refunds exactly one quarter of the unchanged-mode leading loss. In the even critical-pole scaling \(m=n/2\), the normalized pole is \(p=n/\|A\|\), so fixed \(h\) gives \(p(A)-p(\mathrm{carousel})=3\pi^3h/n^3+O_h(\log n/n^4)\). This is below the \(m^{-2}\) window; extrapolating the fixed-\(h\) theorem to a positive density of defects is not justified.

Archive reuse in the same session: [March projective seam](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), [June baseline/defect separation](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df), [September boundary separation](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc). The small-support determinant-price read and fractional one-mark inequalities address other questions; this calculation only uses the flat discrete rotation basis and the actual perturbation of its leading mode.
