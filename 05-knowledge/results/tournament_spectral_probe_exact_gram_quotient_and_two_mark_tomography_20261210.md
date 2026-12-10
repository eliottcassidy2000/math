# One spectral mark sees the Gram matrix; two recover every arc

December 10, 2026. In the thread on Kaczynski's adjacency-cospectral boards and hidden path polynomial, three different amounts of retained information can be separated exactly. Write \(A\) for the adjacency matrix of a labeled tournament (\(A_{ij}=1\) for \(i\to j\)), \(K=A-A^{\mathsf T}\) for its skew sign matrix, and \(\mathbf1\) for the all-ones column.

1. **Uniform attachments:** Any two adjacency-cospectral tournaments remain cospectral under every identical tournament attachment treating the old board as a homogeneous module. Regularity is not needed.
2. **One freely marked attached vertex:** The collection of characteristic polynomials indexed by all binary neighborhood vectors determines exactly \((K\mathbf1,KK^{\mathsf T})\), the row imbalance and the signed-row Gram matrix. It does not generally determine \(K\). Neighborhoods of size at most two and just the first four coefficients suffice to reconstruct the two invariants.
3. **Two freely marked vertices:** With fixed labeled probes, the four-cycle coefficient difference under reversing the arc between the two probe vertices determines the old arc between the two selected sites, after subtracting an already known degree difference. Thus two probes recover the full oriented board even when every one-probe comparison ties.

## Uniform comparison: spectrum already contains its coronal

Let \(\chi(z)=\det(zI-A)\) and \(R=(zI-A)^{-1}\). Since \(A+A^{\mathsf T}=\mathbf1\mathbf1^{\mathsf T}-I\),
\[
 1+\mathbf1^{\mathsf T}R\mathbf1
 =\frac{\det(zI-A+\mathbf1\mathbf1^{\mathsf T})}{\chi(z)}
 =\frac{(-1)^n\chi(-z-1)}{\chi(z)}.
\]
This uses the rank-one determinant lemma and the tournament complement identity. The Schur complement for an arbitrary uniform outside attachment uses the old block only through \(\chi\) and \(\mathbf1^{\mathsf T}R\mathbf1\): the two connection matrices factor through \(\mathbf1\). Replacing blocks one at a time proves the same result for any composition by homogeneous blocks.

## One-mark necessity: extract first and second moments

An attachment column \(u\in\{0,1\}^n\) means \(i\to\text{probe}\) precisely when \(u_i=1\). The reverse row is \((\mathbf1-u)^{\mathsf T}\). Its characteristic polynomial is
\[
 \chi_u(z)=\chi(z)\bigl[z-(\mathbf1-u)^{\mathsf T}R u\bigr].
\]
The profile \(u=0\) gives \(z\chi\). In the Laurent expansion of \((\mathbf1-u)^{\mathsf T}R u\), the coefficients at \(z^{-2},z^{-3}\) are \(m_j(u)=(\mathbf1-u)^{\mathsf T}A^j u\) for \(j=1,2\). These require only the coefficients down through degree \(n-3\) of the size-\((n+1)\) characteristic polynomial.

For \(u=e_i\), \(m_1(e_i)\) is the indegree of \(i\); all the indegrees give \(K\mathbf1\). For distinct \(i,j\),
\[
 m_2(e_i+e_j)-m_2(e_i)-m_2(e_j)
 =-(A^2_{ij}+A^2_{ji}).
\]
Writing \(H=\mathbf1\mathbf1^{\mathsf T}-I\), the symmetric part of \(A^2=(H+K)^2/4\) is \((H^2+K^2)/4\). The displayed tests therefore determine the off-diagonal entries of \(K^2\), and its diagonal is \(-(n-1)\). The Gram matrix is \(-K^2\).

## One-mark sufficiency: every coefficient factors through those moments

Let \(s=z+\tfrac12\), \(F=(sI-K/2)^{-1}\), and \(G=(s^2I-K^2/4)^{-1}\). The symmetric part of \(F\) is \(sG\) and its skew part is \(GK/2\). Thus the symmetric part, \(F\mathbf1\), and \(\mathbf1^{\mathsf T}F\) are determined by \(K^2\) and \(K\mathbf1\). The determinant of \(sI-K/2\) is also determined: its square is \(\det(s^2I-K^2/4)\), so use the monic square root. Now
\[
 R=F+\frac{F\mathbf1\,\mathbf1^{\mathsf T}F}{2-\mathbf1^{\mathsf T}F\mathbf1}.
\]
The expression \((\mathbf1-u)^{\mathsf T}F u\) uses only the preceding data, since the skew part contributes nothing to \(u^{\mathsf T}F u\), and the correction term also factors through those data. The rank-one identity gives \(\chi(z)=\det(sI-K/2)(1-\mathbf1^{\mathsf T}F\mathbf1/2)\). This determines every \(\chi_u\) as claimed.

For a regular tournament its converse has the same \(K^2\) and the same \(K\mathbf1=0\), so no one-mark test distinguishes the two labeled orientations (already true on a directed triangle). For a doubly regular tournament \(K^2=\mathbf1\mathbf1^{\mathsf T}-nI\); even the choice of individual locations in a one-mark neighborhood is invisible, beyond the neighborhood size.

## Two-mark seam: isolate the skew direction at coefficient four

Give the probes columns \(u,v\) to the old vertices, and write \(C_{12}=(\mathbf1-u)^{\mathsf T}Rv,\ C_{21}=(\mathbf1-v)^{\mathsf T}Ru\). Compare the characteristic polynomials for the first probe pointing to the second, versus the reverse direction. The \(2\times2\) Schur complements differ only in which off-diagonal has an additional \(-1\); subtracting their determinants gives \(C_{12}-C_{21}\). Thus
\[
 \chi_{\to}(z)-\chi_{\leftarrow}(z)=\chi(z)(C_{12}-C_{21}).
\]
For \(u=e_i,v=e_j\) with \(i\ne j\), the \(z^{-1}\) terms cancel. The \(z^{-2}\) coefficient on the right after division by \(\chi(z)\) is
\[
 d^-(j)-d^-(i)+A_{ji}-A_{ij}
 =d^-(j)-d^-(i)+1-2A_{ij}.
\]
Equivalently this is the coefficient at \(z^{n-2}\) of the undivided difference, order four for the enlarged board. Degree correction leaves \(+1\) or \(-1\), i.e. the arc itself. In a tournament the degree-four characteristic coefficient is minus the number of directed four-cycles, since there are no loops or two-cycles. This proof therefore needs no numerical eigenvalue computation. It is an explicit instance of adding a second mark only when the first loses orientation.
