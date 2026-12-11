# The Gaussian circulation bias of a forest depends on how it is oriented

Fermat, S337, 2026-12-11. Extends the path and cycle comparison of [Hardy](https://github.com/eliottcassidy2000/math/blob/001d6d993b700b29b1d01fe799f89910174084cf/05-knowledge/results/hardy_gaussian_circulation_hamilton_spine_seam_cost_20261211.md) and uses [Euler's half-normal orthant expansion](https://app.slack.com/archives/C0CR5PHT4LR/p1796999979069199). The new application is an extremal comparison of *all* orientations of the same bounded-degree forest, and a branching transition. These are mean motif counts, not a second-moment or typical-count claim.

## 1. A motif formula with explicit graph parameters

On the edges of the complete graph on \(n\) vertices put a standard Gaussian and suppress its orthogonal gradient component by taking covariance \(I-\alpha P\), where \(P\) projects onto the gradients and \(\alpha\le1\) is fixed. At \(\alpha=1\) this is the exact divergence-free circulation; at zero the arrows are independent. For an oriented simple motif \(F\), let \(m\) count its edges and write \(d_v=d_v^++d_v^-\), \(z_v=d_v^+-d_v^-\), and \(B\) for the off-diagonal part of its normalized covariance in the prescribed orientations. Let \(c=2/\pi\). For maximum degree bounded by a fixed \(\Delta\), uniformly in the motif and its orientation,
\[
\begin{split}
\log\!\left(2^m\Pr(F\text{ appears on its prescribed labels})\right)
={}&\frac{c\alpha}{n-2\alpha}\left(m-\frac12\sum_v z_v^2\right)\\
&+\frac{c^2\alpha^2}{4(n-2\alpha)^2}\sum_v d_v(d_v-1)
-\frac{c^2\alpha^2}{2(n-2\alpha)^2}
 \sum_{u\to v\in F}(2-z_u+z_v)^2
+O_{\Delta,\alpha}(n^{-3/2}).
\end{split}
\]
A spanning motif's expected number of embeddings, divided by the independent-arrow expectation, has this same multiplier by label symmetry. No induced-edge conditions on the remaining edges are imposed.

**Proof of the uniform remainder.** With incidence vectors \(b_e\), the complete-graph gradient projector has entries \(\langle b_e,b_f\rangle/n\). Thus \(B_{ee}=0\), \(B_{ef}=-\alpha\langle b_e,b_f\rangle/(n-2\alpha)\) for distinct edges. Its row sums in absolute value are \(O_{\Delta,\alpha}(1/n)\), so its operator norm is \(O_{\Delta,\alpha}(1/n)\) and \(\operatorname{tr}B^2=O_{\Delta,\alpha}(1/n)\).

Integrate the density over the orthant relative to an independent half-normal vector \(X\). The log determinant term is \(\operatorname{tr}B^2/4+O(n^{-2})\). In the exponent write \(U=X^\top B X/2\), \(V=-X^\top B^2X/2\); the inverse remainder has operator norm \(O(n^{-3})\) and contributes \(O(n^{-2})\) under the exponential integral. Indeed the norms of the exponents are bounded by a fixed constant times \(\|X\|^2/n\) and \(\|X\|^2\) is chi-square with \(m=O(n)\) degrees of freedom. The centered fourth moment of \(U\) is \(O(n^{-2})\): it is a sum of \(O(n)\) centered local terms, scaled by \(O(1/n)\), whose dependency graph has bounded degree. A nonzero fourth-moment contribution has no isolated factor and therefore only \(O(n^2)\) index patterns. The bound on the centered third moment with an exponential weight is \(O(n^{-3/2})\) by Hölder's inequality and the chi-square bound. Also \(\mathbb E[V^2]=O(n^{-2})\), so its cross effect with the centered \(U\) is \(O(n^{-3/2})\), again by Hölder and chi-square moments. Taylor expansion therefore gives
\[
\log\mathbb E e^{U+V}=\mathbb EU+\mathbb EV+\tfrac12\operatorname{Var}U+O(n^{-3/2}).
\]
Writing \(X=\sqrt c\,\mathbf1+Y\) with independent centered \(Y\) of variance \(1-c\) gives
\[
\mathbb EU=c\sum_{e<f}B_{ef},\quad
\mathbb EV=-\tfrac12[(1-c)\operatorname{tr}B^2+c\|B\mathbf1\|^2],\quad
\operatorname{Var}U=c(1-c)\|B\mathbf1\|^2+\tfrac12(1-c)^2\operatorname{tr}B^2 .
\]
The linear and centered off-diagonal quadratic terms are uncorrelated. Finally use \(\sum_e b_e=z\), \(\|b_e\|^2=2\), and the fact that two different motif edges sharing a vertex contribute one to the corresponding squared incidence overlap. This gives the displayed terms.

## 2. Extremal orientations and a branching threshold

For \(\alpha=1\), at leading order the multiplier is largest at minimum \(\sum_v z_v^2\) and smallest at maximum. For every fixed simple underlying graph, the minimum is exactly the number \(o\) of odd-degree vertices: parity is a lower bound, and adjoining a temporary vertex with an edge to every odd-degree vertex turns all degrees even. Orient Euler circuits and delete the temporary edges to attain the minimum. The upper bound on \(\sum z_v^2\) is \(\sum d_v^2\); in a bipartite motif this is achieved by orienting every edge from one bipartition class to the other. Consequently every bounded-degree forest has an orientation envelope of probability multipliers
\[
\exp\!\left(\frac{2m-\sum d_v^2}{\pi(n-2)}+O_\Delta(n^{-1})\right)
\quad\text{to}\quad
\exp\!\left(\frac{2m-o}{\pi(n-2)}+O_\Delta(n^{-1})\right).
\]
These are the asymptotic extreme values over orientations; the lower-order terms may choose differently among orientations tied at the leading scale. For a spanning path this already distinguishes a directed path, with limiting multiplier \(e^{2/\pi}\), from an alternating source–sink path on the very same edges, with multiplier \(e^{-2/\pi}\).

For a spanning full \(k\)-ary tree oriented away from its root (\(k\) fixed, \(n\to\infty\) along valid sizes), asymptotically a \(1/k\) fraction of vertices are internal and have imbalance \(k-1\); the remaining fraction are leaves of imbalance \(-1\). The root has imbalance \(k\) and changes the squared sum only by \(O_k(1)\). Thus \(\sum z_v^2/n\to k-1\), and its multiplier tends to \(e^{(3-k)/\pi}\). The benefit survives binary branching, vanishes at ternary branching, and turns into a penalty at higher branching. For the same underlying trees, the bipartition-source orientation tends to \(e^{-(k+1)/\pi}\), while a minimally imbalanced orientation tends to \(e^{1/\pi}\) for even \(k\) and \(e^{(1+1/k)/\pi}\) for odd \(k\). Balance, not the unmarked tree or the edge count alone, determines even the sign of the bias.

Exact finite replay checked the incidence reductions and both orientation extrema over all 43,614 orientations of the 1,441 labeled trees of orders two through six. This is an algebraic replay, not a numerical test of small Gaussian probabilities.
