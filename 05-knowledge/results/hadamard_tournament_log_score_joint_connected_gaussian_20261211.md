# Connected Walsh shapes have independent Gaussian limits

December 11, 2026. The [five-vertex connected-tree expansion](hadamard_tournament_log_residual_five_vertex_trees_20261211.md) gives more than a variance. In a uniform labeled tournament, the centered log Hamiltonian count, after removing the affine score readout, has a Gaussian limit at scale \(n^{-3/2}\), jointly **independent in the limit** of the score fluctuation at scale \(n^{-1/2}\). The three individual tree terms also converge jointly and independently, with variances \(2,8,6\) after that scaling. This is a statement about finite-dimensional weak convergence, not a conditional law at every exact score.

## Connected signed-graph lemma

For each fixed connected simple graph \(F\) with at least one edge, put
\[
 W_F(n)=\frac1{n^{v(F)/2}}\sum_{S\cong F} \epsilon_{F,n}(S)\prod_{e\in S}X_e.
\]
Here \(S\) ranges over the distinct labeled edge sets in \(K_n\), the tournament arc coordinates \(X_e\) are independent Rademachers, and the signs \(\epsilon_{F,n}(S)\in\{\pm1\}\) may be assigned arbitrarily to the supports. For any finite family of pairwise nonisomorphic such \(F\), the vector \(W_F(n)\) converges to independent centered normals with variances \(1/|\operatorname{Aut}F|\).

Expand a fixed mixed moment as an ordered collection of copies. A summand is nonzero only when every edge of their union occurs an even number of times. In particular every used vertex lies in at least two copies: take any incident edge in the copy that first introduces this vertex and then another occurrence of that edge. Hence the number of union labels is at most \(\frac12\sum_\text{copies}v(F)\). To attain equality, each vertex lies in precisely two copies. For an edge in copy \(i\), the partner copy at both its endpoints must be the same, since that edge must occur again. Connectivity propagates the partner throughout copy \(i\); applying the same argument to the partner forces identical edge supports and no other copy in that connected component. Thus equality gives precisely vertex-disjoint pairs of identical copies, of the same graph shape within each pair.

Each such pairing has multiplicity \((n)_{\sum v(F)/2}\) divided by a factor \(|\operatorname{Aut}F|\) for each pair. Its two signs square to one. All other terms lose at least half one vertex exponent and hence are \(O(n^{-1/2})\) after normalization: the number of equality patterns for finitely many copies is bounded independently of \(n\). This proves convergence of every joint moment to the Gaussian pairing moment; method of moments for linear combinations then proves the vector claim. When the total input vertex count is even the error in that fixed moment is \(O(1/n)\). The proof does not rely on edge counts being tree-sized, only on connectivity of each input shape.

## Apply at both Hamiltonian scales

Put \(L=\log(H/\mathbb EH)\), and let \(Q\) be its degree-two score readout inherited from \(H/\mathbb EH-1\). With \(b_n=1+2(n-4)/(n)_2\), the linked expansion implies
\[
  L-\mathbb EL-b_nQ=Y_P+Y_T+Y_\star+O_{L^2}(n^{-2}),
\]
where each \(Y\) uses just its five-vertex shape: \(P_5\), the extended-arm fork, or \(K_{1,4}\). The common absolute coefficient within each shape is asymptotic to \(2n^{-4},4n^{-4},12n^{-4}\), respectively. Also \(Q\) is the single signed wedge statistic with coefficient magnitude \(2/(n)_2\). The lemma therefore yields
\[
 (\sqrt n\,Q,\ n^{3/2}Y_P,\ n^{3/2}Y_T,\ n^{3/2}Y_\star)
 \ \Longrightarrow\ 
 (Z_2,Z'_2,Z_8,Z_6),
\]
independently, with subscripts denoting variances. The \(L^2\) error above tends to zero at the residual scale, so \((\sqrt n\,Q,\ n^{3/2}(L-\mathbb EL-b_nQ))\) converges to independent centered normals of variances \(2,16\). One can replace \(b_n\) by the exact least-squares coefficient: by Cauchy–Schwarz the scale-\(n^{-2}\) error changes that fitted coefficient by \(O(n^{-3/2})\), and its contribution at the residual scale is \(O_{L^2}(n^{-1/2})\).

Converse-invariant observables here also transfer to uniform converse-merged classes via the previously established exponentially small labeling bias in total variation. The mechanism is stricter than uncorrelatedness: at the maximal vertex budget an input copy is forced to stay with exactly one partner across its entire connected support. A disconnected shape can pair its separate components independently and need not be Gaussian.

## Disconnected shapes give Wick products, not new Gaussian coordinates

Suppose a shape consists of \(m_j\) components of connected type \(F_j\), and use multiplicative signs across the components. Retain the same normalization by the total number of vertices and sum once over unordered component placements. Then the shape equals
\[
 \prod_j \frac{{:W_{F_j}(n)^{m_j}:}}{m_j!}+o_{L^2}(1),
\]
where the Wick polynomial uses the limiting variance \(1/|\operatorname{Aut}F_j|\). To see this, first order the same-type components and divide by \(\prod m_j!\). In the mixed moment counting, the maximal-label argument pairs the connected components individually, but pairing two components *inside the same shape factor* is forbidden by the disjoint placement defining that factor. These are exactly the Gaussian Wick pairings. In particular the shape's squared moment and its mixed moment against the displayed polynomial both converge to the squared moment of that Wick product, as does the polynomial's squared moment by the connected lemma. Applying this to the square of their difference proves the \(L^2\) assertion, without assuming a high-degree polynomial law is moment-determinate.

For example, the unordered two-disjoint-wedge sum is asymptotically \((W_{P_3}^2-1/2)/2\), since \(P_3\) has automorphism group of order 2. This is the exact reason that the leading disjoint Walsh contributions are nonlinear functions of an existing coordinate, whereas the three touching five-vertex trees are new independent coordinates at their own scale.
