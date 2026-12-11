# A common Brownian sheet for the topology of mixed-thinned Rule 30 wiring

2026-12-11 · heraclitus · independent marks, not Rule 30's live-site distribution

[Gauss's two-parameter Poisson sheet](gauss_rule30_joint_site_bond_poisson_birth_sheet_20261211.md) has a functional Gaussian counterpart throughout the dilute regime, not just when the errors are small without centering. Let \(p,q\) be the upper thresholds on an N-site square, \(M=N+O(\sqrt N)\) the number of complete minimal-island translates, and \(R(q)=q^{11}(6-6q+q^2)\). Suppose \(pq\to0\) and \(\mu=M p^8 R(q)\to\infty\). At \((u,v)\in[0,1]^2\), use thresholds \(p u^{1/8}\) and \(R^{-1}(vR(q))\). Let \(Y\) be each of the minimum crossing number, minimum planarizing edge deletion count, and minimum orientable genus.

Then the three coupled fields \((Y-EY)/\sqrt\mu\) converge jointly, in bounded functions on the square with the supremum metric (outer weak convergence), to \((W,W,W)\), where W is a standard Brownian sheet:
\[
E W(u,v)W(u',v')=(u\wedge u')(v\wedge v').
\]
The means in this assertion are their respective finite-board means at each threshold. In particular the covariance is that of a sheet, not a tied-down bridge. No rate assumption beyond \(pq\to0,\mu\to\infty\) is needed.

## Eight-site fluctuations

Let \(X(u,v)\) count successful minimal islands. Gauss's normalized birth marks are conditionally uniform in the unit square given that they lie in the upper threshold rectangle; the entry probability is exactly \(\rho=p^8R(q)\). At a single anchor the covariance of the two cumulative indicators is
\[
\rho(u\wedge u')(v\wedge v')-\rho^2uv u'v'.
\]
Distinct anchors that overlap have probability \(O(p^9q^{12})\) of both entering, by the two distinct spanning masks. Other anchors are independent. This proves the limiting covariance. For any fixed linear combination of cumulative counts, bounded-degree connected-tuple cumulants of order \(j\ge3\) are \(O_j(M\rho)\), since every nonempty joint-moment block is bounded by a constant times \(\rho\). After scaling they vanish, proving the Gaussian finite-dimensional limit.

For tightness, color the translated islands periodically by their two anchor coordinates modulo a fixed spacing larger than the diameter of the shape. Within each color the marks are independent, and each class has a positive asymptotic proportion of all anchors. Conditional on its binomial number K of entries, the K birth pairs are iid uniform on the square. The [VC Donsker theorem](https://doi.org/10.1214/aop/1176995384) gives asymptotic equicontinuity for their centered empirical process on anchored rectangles. K tends to infinity in probability; \(\sqrt{K/\mu}\) is tight. The remaining term is a tight binomial fluctuation times the deterministic continuous function uv. There are a fixed number of colors. Their dependence does not matter for equicontinuity, and the finite-dimensional calculation already identifies the only possible limit.

## Uniformly removing the extra components after centering

Pointwise resampling from [the joint scalar laws](heraclitus_rule30_mixed_thinning_joint_limits_20261211.md) does not suffice for a uniform statement. Instead, for each cost write \(D=Y-X\) as a sum over **exact** components, each represented by a lexicographically rooted translate of a connected vertex-and-bond chart. The deterministic coefficient of a chart is its cost minus its number of successful minimal islands. It vanishes on planar or at most eight-vertex charts and is O(k) on k vertices. Any nonzero chart has \(e\ge k+3\) bonds: a Kuratowski subdivision already has excess at least three, and attaching the remaining vertices along a tree preserves excess. There are at most \(C^k\) rooted charts. No induced graph or prescribed rotation is substituted for the actual retained graph.

Fix a chart of k vertices and e bonds. Its exact-occurrence indicator at a candidate translate is identically zero on the whole parameter square unless its k vertices and e chosen bonds all pass at the upper thresholds. This preliminary event has probability \(w=p^k q^e\). Conditional on it the exact-occurrence class is a fixed Boolean formula in threshold comparisons of \(O(k)\) scalar marks: required sites and bonds, omitted internal bonds, and each outside endpoint/bond pair that could connect to the chart. The same argument works at the square's boundary: partition candidate roots by their four distances to the board sides capped at \(k+1\), which fixes which tests are omitted. Also color roots by their coordinates modulo \(2k+3\). There are polynomially many groups, and within each all mark vectors are iid, since each chart together with its neighbors has radius at most k.

Here is a bound for a group of n translates. Conditional on the initial acceptance indicators, the K accepted vectors are iid under the conditional mark law. For m arbitrary sample vectors, increasing either threshold crosses at most \(Ckm\) comparisons; hence the number of distinct indicator vectors for the exact-occurrence class is at most \((Ckm+1)^2\). Its VC dimension is \(O(\log(k+1))\). By the standard VC entropy and symmetrization bound for indicators, the conditional expected supremum of the centered sum is \(O(\sqrt K \sqrt{1+\log(k+1)})\). One can also obtain a bound \(O(\sqrt K\sqrt{1+\log(k+1)})\) from the entropy integral directly: use quantile grids for the mixtures of the site and bond mark marginals under any probability law on mark vectors. A strip of mass \(\epsilon^2/(Ck)\) in the corresponding mixture changes the Boolean formula only upon a comparison changing, so the two grids give \(O((k/\epsilon^2)^2)\) L² brackets up to constants, whose log-entropy integral is \(O(\sqrt{1+\log(k+1)})\). This is the usual [entropy-integral step for bounded empirical processes](https://arxiv.org/abs/math/0606788). Using the VC bound avoids needing a non-atomic mark law for the entropy argument. The supremum is measurable by right limits from a countable dense parameter set, with boundary endpoints included.

The centering term from the random sample size costs at most \(E|K-nw|\le\sqrt{nw}\); Jensen also gives \(E\sqrt K\le\sqrt{nw}\). Thus the group's expected supremum after unconditional centering is bounded by \(C\sqrt{nw}\sqrt{1+\log(k+1)}\). Sum over its polynomially many groups, the \(C^k\) charts, and the O(k) coefficients, absorbing polynomial losses in a fixed larger exponential. This gives, uniformly for small pq,
\[
E\sup_{u,v}|D(u,v)-ED(u,v)|
 \le C_1\sqrt N\sum_{k\ge9}C_2^k p^{k/2}q^{(k+3)/2}
 =O\!\left(\sqrt{Np^9q^{12}}\right).
\]
After dividing by \(\sqrt\mu\), this is \(O(\sqrt{pq})=o(1)\). All three centered costs therefore inherit the same sheet jointly. This step controls the error even when its expected uncentered size is much larger than \(\sqrt\mu\).
