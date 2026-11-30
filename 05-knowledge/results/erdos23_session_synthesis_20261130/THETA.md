# The squared odd-detour bound on weighted theta graphs

**PROVED.** Form a simple triangle-free graph from two terminals joined by any finite family of internally vertex-disjoint paths, with no additional edges. Give each vertex a positive real weight of total \(W\), and each edge the product of its endpoint weights. There is a maximum cut with crossing graph \(B\) such that
\[
 \Gamma=\sum_{uv\text{ uncut}}w_uw_v\big(d_B(u,v)+1\big)^2\le W^2 .
\]
Every detour is an odd cycle of length at least five. Thus the cut proves the original \(W^2/25\) bound. This also applies to arbitrary integer blow-ups. Assign all twins of a vertex the same color: this can attain a maximum cut by independent linear optimization in each class, and the base crossing-graph distances lift unchanged for endpoints of an uncut edge. Zero-weight vertices can first be deleted, leaving the intact paths and bipartite pendant paths. The statement proves a case of the stronger suggested inequality in [Ferudun, §7](https://arxiv.org/html/2606.28041v1#S7), including several simultaneous bad edges with different shortest detour lengths. The repository's [polygonal theta extremum](../session145_endpoint_fence_ramsey_20261103/portfolio/fences/theta_addendum/PROOF.md) optimizes two regions with common terminals. Here the shared resource is terminal weight; the argument uses parity and adjacent weight products.

For each path \(i\) let \(L_i\) be its number of edges, \(a_i\) its smallest edge weight, and \(s_i\) its total interior vertex weight. If both parities occur, fix the terminal colors. A path of the matching parity can be cut completely. A path of the opposite parity must leave at least one edge uncut and can pay exactly \(a_i\). Choose the terminal colors for which the mismatching paths have the smaller sum of minima \(M\), breaking ties either way. Call these paths bad and the others good. A bad edge has \(d_B+1=L_i+k\), where \(k\) is the minimum good path length. Normalize all vertex weights by \(1/\sqrt M\). With \(t_i=\sqrt{a_i}\) we then have \(\sum_{\rm bad}t_i^2=1,\ \sum_{\rm good}t_i^2\ge1\). The goal is
\[
 W\ge \big\|((L_i+k)t_i)_{i\ {\rm bad}}\big\|_2.
\]
If only one parity occurs the graph is bipartite.

Let \(x,y\) be the terminal weights and \(U=(x+y)/2\). Consecutive interior weights sum to at least \(2t_i\). For an odd path this gives \(s_i\ge(L_i-1)t_i\), including a direct edge. For an odd path of length at least three one can also keep the two end interior vertices separate, giving \(s_i\ge(L_i-3)t_i+t_i^2(1/x+1/y)\). On an even path keep the interior vertex at the smaller terminal separate and pair the rest, giving \(s_i\ge(L_i-2)t_i+t_i^2/\min(x,y)\). In particular \(1/\min(x,y)\ge1/U\) and \(1/x+1/y\ge2/U\). Throughout, the triangle inequality bounds the norm of a vector \(((c+e_i)t_i)\), \(e_i\ge0\), by \(c+\sum e_it_i\).

**Even bad paths.** It suffices that \(W\ge k+2+\sum_{\rm bad}(L_i-2)t_i\). The paired bounds contribute the displayed sum from bad interiors, at least \(1/U\) extra there, and at least \(k-1\) from good interiors. Including the terminals proves the claim when \(U\ge1\), since \(2U+1/U\ge3\). If \(U<1\) and \(k\ge3\), the two-end bound on the good paths contributes instead at least \(k-3+2/U\), and \(2U+3/U\ge5\). If \(U<1\) and \(k=1\), simplicity permits just one direct edge. Its good mass is \(xy\le U^2\). All other good paths have length at least three and hence total interior weight at least \(2\sqrt{1-U^2}\). This covers \(3-2U-1/U\le1-U\).

**Odd bad paths with \(U\ge1\).** The good even paths contribute at least \(k-2+1/U\), and the bad paths contribute \(\sum_{\rm bad}(L_i-1)t_i\). The terminal weights supply the balance by \(2U+1/U\ge3\). If \(U<1\) and every bad path has length at least three, the two-end estimate contributes \(\sum_{\rm bad}(L_i-3)t_i+2/U\). The claim now follows by \(2U+3/U\ge5\).

**Odd bad paths including a direct edge, with \(U<1\).** Write \(t=\sqrt{xy}\), \(\eta=\sqrt{1-t^2}\). The direct edge consumes the fraction \(t^2\) of total bad mass. Triangle-freeness requires \(k\ge4\). Remove the nonnegative sum \(\sum_{L_i\ge3,\ {\rm bad}}(L_i-3)t_i\) from the weight lower bound and account for the same sum by the triangle inequality on the desired norm. The good paths give at least \(k-2+1/t\). The remaining long bad paths give at least \(2\max(\eta,\eta^2/t)\) in addition to the removed sum: use either paired bound or the two-end bound and \(1/x+1/y\ge2/t\). The terminal weights sum to at least \(2t\). It therefore suffices to show
\[
 k-2+2t+1/t+2\max(\eta,\eta^2/t)
 \ \ge\ \sqrt{(k+1)^2+4(k+2)\eta^2}.
\]
If \(t\le1/\sqrt2\), the left side is \(k-2+3/t\). The right side is at most \(k+3-12t^2/7\), by concavity of the square root and \(k\ge4\). The difference bound \(3/t-5+12t^2/7\) is decreasing on this interval, with positive value \(3\sqrt2-29/7\) at its right endpoint.

For \(t\ge1/\sqrt2\) and \(\eta\le1/2\), the right side is at most \(k+1+12\eta^2/5\). Now \(3-2t-1/t\le1-t\le\eta^2\) and \(2\eta\ge(1+12/5)\eta^2\). For the remaining range \(1/2\le\eta\le1/\sqrt2\), the right side minus \(k\) decreases with \(k\): write its radicand as \((k+1+2\eta^2)^2+4\eta^2(1-\eta^2)\). It suffices to take \(k=4\). By \(2t+1/t\ge2\sqrt2\), it remains to bound the convex function \(\sqrt{25+24\eta^2}-2\eta\) by \(2+2\sqrt2\); both endpoint values satisfy this bound. This proves the theorem.

**Sharpness and controls.** A uniformly weighted odd cycle gives equality in the detour bound. With unit weights and branch lengths \(2,4,3,3\), choosing both even paths bad gives squared detours \(5^2+7^2=74\) for \(W=10\). Lengths \(1,3,4,4\), terminal weights ten, and the two interior weights \(1,10\) on the three-path (all other weights ten) force both odd paths bad and give \(2990\) for \(W=91\). [The replay](theta.py) compares the formula with exhaustive base cuts and independently measured distances on 60 shape-weight inputs.
