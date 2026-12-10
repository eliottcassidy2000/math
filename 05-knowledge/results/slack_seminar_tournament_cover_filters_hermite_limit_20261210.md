# The higher cover filters converge to a single Hermite tower

Dec 10, 2026. This strengthens [Shannon's even-run cancellation filters](https://app.slack.com/archives/C0CR5PHT4LR/p1796946755013679) from variances to joint distribution. Let \(Q_j\) count ordered covers by j nonempty paths in a uniform random n-vertex tournament, and use the expectation-normalized versions \(Q_j/\mathbb E Q_j\). For fixed d take their unique linear combination over \(j=1,\ldots,d+1\) with marked factor
\[
 f_d(r)=n^{-d}\prod_{i=0}^{d-1}(r-2i)
\]
in the shared-path Gram, and call it \(Z_{n,d}\). For every fixed number of filters,
\[
 \big(n^{3d/2}Z_{n,d}\big)_{d=1}^{D}
 \ \Longrightarrow\
 \big(2^{3d/2}\operatorname{He}_d(G)\big)_{d=1}^{D},
 \qquad G\sim N(0,1),
\]
with probabilists' Hermite polynomials. Despite exact finite orthogonality of the leading sectors, the limit variables are **not independent**: they are different polynomials of the same triangle-score fluctuation.

## The Fourier sectors

Use independent antisymmetric orientation signs \(\epsilon_{ij}\) (one independent sign per unordered edge). The normalized Hamilton count is the mean over all orders of the product of \(1+\epsilon_{ij}\) along the consecutive edges; for \(Q_j\) also average the j−1 cuts. A Fourier support must be a disjoint union of paths. For a support with r edges and c components, average over reversal of each path component in the order, so only even-length paths survive. Its coefficient has magnitude \(2^c/(n)_r\) with the sign of the oriented path monomial; requiring cuts to avoid the support multiplies by \(\rho_j(r)=\binom{n-1-r}{j-1}/\binom{n-1}{j-1}\). These polynomials form a basis through degree d, yielding the stated filter. On the first living sector \(r=2d\) only d disjoint length-two paths contribute at leading \(L^2\) scale: a fixed pattern with fewer c components has \(O_d(n^{r+c})\) embeddings and squared coefficient \(O_d(n^{-2r-2d})\). For \(r=2j>2d\), for \(2j\le n/2\), the aggregate normalized run weight is \(O((C/n)^j)\): choose the even lengths of the c runs in at most \(\binom{j-1}{c-1}\) ways and their starts in at most \(n^c\) ways, then use \((n)_{2j}\ge(n/2)^{2j}\) and \(c\le j\). Multiplying by \(f_d(r)^2=O_d((1+r)^{2d}/n^{2d})\) and summing gives tail variance \(O_d(n^{-3d-1})\). For \(r>n/2\), the weight is bounded by \(\binom{n-1}r 2^{r/2}/(n)_r\le 2^{r/2}/r!\), negligible. Thus \(n^{3d/2}Z_{n,d}\) differs by \(o_{L^2}(1)\) from the leading sector below.

## One wedge chaos

Let \(\mathcal W_n\) be the \(M=n\binom{n-1}{2}\) unordered-ended directed two-edge wedges, and let \(\chi_w=\epsilon_{uv}\epsilon_{vw}\) for the path with center v. Reversal changes both signs, so this is well defined. Put
\[
 Y_n=M^{-1/2}\sum_w\chi_w,\qquad
 A_{n,d}=d!M^{-d/2}\!\!\sum_{\{w_1,\ldots,w_d\}\ {\rm vertex\text{-}disjoint}}\!\!\chi_{w_1}\cdots\chi_{w_d}.
\]
Set \(A_{n,0}=1\). The leading Fourier sector above is exactly
\[
 \frac{2^{2d} M^{d/2}}{n^d(n)_{2d}}\ A_{n,d}.
\]

First \(Y_n\Rightarrow N(0,1)\) by moments. In a nonvanishing monomial each edge sign occurs evenly. Group the wedges into components according to sharing an edge. A component with s wedges has at most s distinct edges and, since their union is connected, at most \(s+1\) vertices. No singleton component contributes. When \(s\ge3\), \(s+1<3s/2\), giving a lower order of n than the normalization. The leading configurations therefore consist of pairs of identical wedges, with the pairs on mutually disjoint vertices; accidental cross-vertex contacts also lower the order. These pairings give precisely the Gaussian moments.

Next,
\[
 Y_n A_{n,d}= A_{n,d+1}+dA_{n,d-1}+o_{L^2}(1).
\]
An extra vertex-disjoint wedge contributes the first term by multiplicity \(d+1\). An extra wedge identical to one already present cancels it, contributing \(dA_{n,d-1}\) up to an \(O_d(1/n)\) coefficient error: each set of \(d-1\) wedges has \(M-O_d(n^2)\) possible disjoint reinserts, and the resulting monomials are orthogonal.

For the residual overlaps, if the extra wedge shares only vertices, there are \(O_d(n^{3d+2})\) arrangements and every resulting edge monomial has bounded multiplicity. If it shares precisely one edge, cancellation leaves at most one missing vertex to reconstruct. These arrangements number \(O_d(n^{3d+1})\), and every surviving monomial has multiplicity \(O_d(n)\) (choose its missing vertex and a bounded combinatorial assignment of the remaining edges). The extra wedge cannot share edges with two of the old wedges, since they are vertex-disjoint, and sharing both edges with one means it was identical. Orthogonality thus gives \(O_d(1/n)\) residual squared norm in either case. This proves the recurrence.

By Hermite's recurrence and tightness of \(Y_n\), \(A_{n,d}-\operatorname{He}_d(Y_n)\to0\) in probability for each fixed d. The leading sector coefficient after multiplying by \(n^{3d/2}\) tends to \(2^{3d/2}\), proving the joint limit. The base fluctuation can also be read from the tournament score variance: the centered cyclic-triangle count is \(\tfrac14\sum_w\chi_w\), by the three-edge indicator of a cycle. This result concerns random tournaments, not planted paths or arbitrary integer counts.
