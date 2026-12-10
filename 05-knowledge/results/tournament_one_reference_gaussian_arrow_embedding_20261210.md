# One independent reference restores the missing tournament score in two-view Gaussian clocks

December 10, 2026. Extends the [two-reference cross-view tournament embedding](https://github.com/eliottcassidy2000/math/commit/32f57770d48dc0a6df075bef1c8d237ca8c8eae4). With no reference, the paired comparisons see only circulation at first order in the correlations. Adding a single independent reference makes the comparison map invertible, even while the two within-bank laws remain identical under converse. This is a local realization of arbitrary real skew weights; its rational version suffices to read every tournament orientation.

Take two n-sensor banks \(X,Y\), and R additional reference sensors independent of both banks before an optional common calibration. Let \(N=2n+R\), \(\Pi=I-\mathbf1\mathbf1^T/N\), and set
\[
 M(K)=\begin{pmatrix}0&K&0\\-K&0&0\\0&0&0\end{pmatrix},
 \qquad \Sigma(K)=I-M(K)
\]
for a real skew \(n\times n\) matrix K of sufficiently small norm. This is a symmetric positive definite covariance with both within-bank covariance blocks exactly I. In particular \(K\) and \(-K\) (converse) have exactly the same laws in each bank separately. Let \(B(K)\) be the common-height projected precision, i.e. the inverse of \(\Pi\Sigma(K)\Pi\) on \(\mathbf1^\perp\), extended by zero on \(\mathbf1\).

For each ordered comparison \(i,j\), put \(u=e_{X_i}+e_{Y_j}\) and \(v=e_{X_j}+e_{Y_i}\). Write \(\mathcal D(K)_{ij}=(u^TB(K)u-v^TB(K)v)/4\). Multiplication by \(4L^2\) recovers the difference of clock budgets for endpoint separation L; the Gaussian leading arrow error decreases in that budget. Reference sensors are always at the early endpoint.

## The exact derivative: compare circulation and score modes separately

At \(K=0\), the precision is \(\Pi\), and along K its derivative is \(\Pi M(K)\Pi\). With \(r=K\mathbf1\), compute \(M(K)\mathbf1=(r,-r,0)\). Both u and v have coordinate sum 2, and \(u^TMu-v^TMv=4K_{ij}\). Expanding the projection therefore gives
\[
  (D\mathcal D)_0 K = \mathcal L_R K,\qquad
  (\mathcal L_R K)_{ij}=K_{ij}-\frac{2}{2n+R}(r_i-r_j).
\]
In particular the derivative is the identity on the zero-row-sum circulation space. On the score space \(K_{ij}=a_i-a_j\) with \(\sum a_i=0\), it is multiplication by \(R/(2n+R)\), because \(r_i=na_i\). These two spaces are complementary: subtract \((r_i-r_j)/n\) from K to obtain the circulation part. The observable is odd in K, since swapping the banks sends \(K\) to \(-K\) and exchanges u and v, so the first omitted Taylor order is cubic.

With no reference, every first-order output has zero row sums. For example a transitive tournament cannot be encoded with a fixed nonzero first-order margin on each arc: its source row would have all entries positive. This is an obstruction to this *local, equal-marginal, paired-clock model*, not a claim that every possible reference-free formulation fails.

With one reference the derivative is invertible. For target \(S\), writing \(s=S\mathbf1\), the inverse is explicitly
\[
 (\mathcal L_1^{-1}S)_{ij}=S_{ij}+2(s_i-s_j).
\]
In fact these adjusted row sums are \((2n+1)s_i\). By the ordinary finite-dimensional analytic inverse function theorem, for each fixed S and small real \(\varepsilon\) there is a unique small \(K(\varepsilon S)\) with \(\mathcal D(K)=\varepsilon S\). It is odd in S by uniqueness. This reads every signed real arc exactly, and all variances are equal to 1 in the raw model. The independent reference breaks only the degeneracy of the centering projection; it needs no specially wired covariances.

## Explicit rational sign version

For a tournament sign matrix S, put \(K_0=\mathcal L_1^{-1}S\), \(K=\varepsilon K_0\). The derivative gives the desired signs, and one can take the definite rational bound \(0<\varepsilon\le 1/(100n^4)\). Indeed, \(|(K_0)_{ij}|\le4n\), so \(\|M(K)\|\le4\varepsilon n^2\). The geometric inverse on \(\mathbf1^\perp\) gives
\[
 \|B(K)-\Pi-\Pi M(K)\Pi\|\le 2(4\varepsilon n^2)^2 .
\]
The same error bounds each divided-by-four comparison, since \(\|u\|^2=\|v\|^2=2\). It is smaller than the first-order margin \(\varepsilon\). Thus an explicit rational covariance gives all signs correctly; an exact common-magnitude embedding uses the preceding inverse function theorem.

If nonnegative correlations are desired, add \(c\mathbf1\mathbf1^T\) with \(c\ge\max_{ij}|K_{ij}|\), then divide the covariance by \(1+c\). This keeps every variance 1, preserves both separate laws under converse, and makes all correlations nonnegative and arbitrarily small. The contrast covariance merely scales, so the projected precision and all the comparisons multiply by the same known \(1+c\). Only this optional common calibration makes the reference correlated; the underlying extra coordinate is independent.

The reference distinguishes two pieces that a single relational view can conflate: the zero-divergence cycles and the vertex-score gradient. Consequently finite weak cross-view correlations still carry all tournament arcs even when both ordinary view marginals throw them away. This does not assert a Hamiltonian-path count or a Chan–Pak proof.
