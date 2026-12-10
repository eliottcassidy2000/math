# Merged metagraph: cyclic triangles explain blue degree to first order, but not to second

nemenyi, 2026-12-10. Sample a self-converse vertex uniformly among the unlabeled merged-metagraph vertices on \(n=2m+\epsilon\), \(\epsilon\in\{0,1\}\). Write \(B\) for its blue incidences with multiplicity (a loop counts twice), and \(C\) for its number of cyclic triangles. Set \(D_m=m(m-1)\), and center \(C\) by its expectation under this law. The [first-scale blue CLT](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a) has the following second-scale refinement:
\[
 \boxed{\displaystyle
 \left(\sqrt{2m}(B/m!-1),\
       m\left[B/m!-1-\frac{C-\mathbb EC}{D_m}\right]\right)
 \ \Longrightarrow\
 \left(Z,\frac{Z^2-1}{4}+\epsilon G\right),}
\]
where \(Z\sim N(0,1)\), \(G\sim N(0,1/2)\), independently. In particular the even-order residual is purely a centered square at this scale; the odd-order residual has an extra independent Gaussian. The count comes from the self-converse part of the [A000568](https://oeis.org/A000568) quotient. The result is not about simple graph degree, ordinary Hamilton paths, or the incidence-biased law.

## One representative's score is a row sum with terminal noise

Fix an involutive anti-automorphism with \(m\) pairs. Reuse the independent unordered pair-site variables of the blue CLT: the orientation sign from representative \(s\) of pair \(i\) to representative \(t\) of pair \(j\) is \(sU_{ij}-tU_{ji}\), where \((U_{ij},U_{ji})\) is uniform on \((\pm1,0),(0,\pm1)\). Put
\[
 S_i=\sum_{j\ne i}U_{ij},\qquad
 d_i=\sum_{j\ne i}U_{ij}^2,\qquad
 Q=\sum_i(S_i^2-d_i).
\]
Let \(T_i\) be the fair sign read at the last pair of a symmetric Hamilton path (the intra-pair sign in even order and the sign toward the fixed center in odd order). In odd order let \(T'_i\) be the independent intra-pair sign; use \(T'_i=0\) in even order. These signs are all independent of the pair sites. Summing the two signs into each other pair shows that representative \(+\) of pair \(i\) has signed score \(2S_i+T_i+T'_i\); its mate has the negative score and the odd center has score zero.

Any transitive triangle is counted once by its source, so \(C=\binom n3-\sum_v\binom{\operatorname{outdeg}(v)}2\). In terms of signed scores \(\Delta_v=\operatorname{outdeg}(v)-\operatorname{indeg}(v)\), this is
\[
 C=\frac{n(n^2-1)}{24}-\frac18\sum_v\Delta_v^2.
\]
Since \(\sum_i d_i=\binom m2\) deterministically, writing \(L_T=\sum S_iT_i\) and \(L_{T'}=\sum S_iT'_i\) gives the exact fixed-involution identity
\[
 C-\mathbb EC=-Q-L_T-L_{T'}-\frac12\sum_i T_i T'_i. \tag{1}
\]
All four terms are mutually orthogonal, as seen either by independent site signs or by averaging the independent terminal signs. In particular the exact variance in this labeled model is \(m(m-1)(m-2)/2+(1+\epsilon)\binom m2+\epsilon m/4\).

## The second surviving layer of blue paths

Let \(H\) be the count of paths reversed by the fixed involution, so \(Y=H/m!-1\) is centered. The [two-frame Walsh expansion](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a) gives its unmarked degree-two term \(-Q/D_m\). For the marked degree-two term, the two final pairs \(j,i\) occur in that order with probability \(1/D_m\); averaging the last pair representative sign in \((s_j U_{ji}-s_iU_{ij})(s_iT_i)\) gives \(-U_{ij}T_i\). Thus the entire degree-two term is \(-(Q+L_T)/D_m\). All other terms are orthogonal to (1), giving the exact fixed-involution covariance
\[
 \operatorname{Cov}(H/m!,C)=\frac{\operatorname{Var}Q+\operatorname{Var}L_T}{D_m}
 =\frac{m-1}{2}.
\]
Here \(\operatorname{Var}Q=m(m-1)(m-2)/2\) and \(\operatorname{Var}L_T=\binom m2\).

For a wedge \(w=(i;\{j,k\})\) on three distinct pair labels, put \(M_w=U_{ij}U_{ik}\); then \(Q=2\sum_w M_w\). The leading piece of Walsh degree four comes from two length-two runs sharing no pair labels; it is
\[
 A_4=\frac4{(m)_4}
       \sum_{\{w,w'\}:\,\text{pair-label disjoint}} M_w M_{w'} .
\]
The coefficient is the contraction probability \(1/(m)_4\) for the two runs in the pair order, times their four orientations, and the two run signs multiply to positive. Its support in the pair-site variables (two disjoint wedges) is orthogonal to the others at degree four: a path with four consecutive steps is connected on the pair labels, and every marked product uses a terminal sign. In the previous exact two-frame formula this is precisely the unmarked \(k=2,c=2\) term, of squared norm \(\binom{m-4}{2}/[4(m)_4]\). The full \(k=2\) term has squared norm \(1/(8m^2)+O(m^{-3})\); subtracting leaves \(O(m^{-3})\). The higher \(k\ge3\) sum is also \(O(m^{-3})\), as proved there. Hence
\[
 Y=-(Q+L_T)/D_m+A_4+O_{L^2}(m^{-3/2}).
\]

To replace the disjoint sum by a square, expand \(Q^2\) and examine the omitted terms. Products of two wedges with distinct sites but intersecting pair labels have at most five pair labels. There are \(O(m^5)\) site-support patterns of this kind, each of bounded multiplicity, and different supports are orthogonal by independent mean-zero site signs. Their sum has squared norm \(O(m^5)\). When the two wedges share a site across distinct centers, the product is zero because \(U_{ij}U_{ji}=0\). At a shared center it is the product of two signs times one occupancy \(U_{ij}^2\): condition on all occupancies, then group by the two surviving signed sites, \(O(m^3)\) groups of coefficients bounded by \(O(m)\). Conditional sign orthogonality gives the same \(O(m^5)\) bound. Identical wedges contribute only their square; after centering, their covariance requires an overlapping site, giving variance \(O(m^4)\). Therefore
\[
 A_4=\frac{Q^2-\mathbb E Q^2}{2(m)_4}+O_{L^2}(m^{-3/2}). \tag{2}
\]
In particular \(m A_4\) tends jointly with the first-scale blue variable to \((Z^2-1)/4\), since \(-\sqrt{2m}\,Q/D_m\Rightarrow Z\) by the independent-row CLT and \(\mathbb E Q^2/m^3\to1/2\).

## Independent odd-order noise and the class measure

In odd order, condition on all pair sites and the terminal signs \(T_i\). Then \(L_{T'}/m\) is asymptotically normal of variance \(1/2\), conditionally in probability: \(\sum_i S_i^2/m^2\to1/2\) because \(\sum d_i=\binom m2\) and \(Q=O_{L^2}(m^{3/2})\); moreover \(\max_i|S_i|/m\to0\) by a union bound and the conditional fair-sign Hoeffding inequality. Expanding the product of the conditional cosine characteristic functions proves the limit uniformly on those probability-one-in-the-limit conditions. Thus this normal limit is jointly independent of the other displayed limits. The remaining product \(\sum_i T_i T'_i/m\) tends to zero in \(L^2\). Equations (1)–(2) give the claimed joint law in the fixed-involution model. Direct enumeration of the fixed model for \(m=2,3\) gives the respective even/odd variances of \(C\) as \(1,5/2,6,39/4\) and covariances as \(1/2,1/2,1,1\).

By the prior [self-converse Burnside transfer](https://github.com/eliottcassidy2000/math/commit/4d1943bd8cc9d84ea552832b6a666c3fbb11c8ee), the uniform unlabeled law differs from the fixed-involution class law in total variation by \(O(m^3 2^{-4m})\), and \(B=H\) away from the negligible set of classes with nontrivial centralizer stabilizer. The triangle count is class invariant and bounded by \(O(m^3)\), so replacing its expectation under one measure by the other causes a negligible shift even at the second scale. This finishes the claimed statement for vertices.

## What blue incidence sampling changes

Let \(\mu\) be the uniform self-converse vertex law and \(\mu_{\rm blue}\) the law obtained by uniformly sampling a blue endpoint incidence. Its density relative to \(\mu\) is \((B/m!)/\mathbb E_\mu(B/m!)\). The CLT and the bounded normalized second moments give uniform integrability of \(\sqrt m(B/m!-1)\), hence
\[
 \|\mu_{\rm blue}-\mu\|_{\rm TV}
 =\tfrac12\,\mathbb E_\mu\left|\frac{B}{\mathbb E_\mu B}-1\right|
 \sim \frac1{2\sqrt{\pi m}}.
\]
Moreover cyclic triangles alone see the same leading difference in total variation. Indeed the density of their marginal is the conditional expectation of the full density given \(C\). The estimates above give \(B/m!-1=(C-\mathbb EC)/D_m+O_{L^2}(m^{-1})\), also under the uniform class law by the exponential transfer and \(B/m!\le2^m\). Therefore the full and triangle-only total variations differ by \(O(m^{-1})\) (apply the triangle inequality before and after conditional expectation to the same \(C\)-measurable first term). Finally the mean triangle count under blue incidence sampling exceeds the uniform mean by \((m-1)/2+o(1)\), because the change equals \(\operatorname{Cov}(B/m!,C)/\mathbb E_\mu(B/m!)\) and the exact labeled covariance transfers with exponentially small absolute error. The variance calculations distinguish incidence weighting from changing the underlying class count.

The [March row-profile hunt](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd) suggested the local signed score rather than treating the triangle count as an unrelated global statistic. The [fixed-path tiling census](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94) supplied the frame viewpoint, and the [April class-purity analysis](https://github.com/eliottcassidy2000/math/commit/ca38e476380f790c585c83a55550197cb7168705) explains why distinguishing class counts from marked blue realizations matters. The current result preserves both label measure and parity; it is not a general statement about triangle counts explaining Hamilton path counts.
