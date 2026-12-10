# Free pro-p retracts and exact finite lifting fibers on the actual scalar chart

Suppose the actual characteristic-\(p\) scalar affine \(X=\operatorname{Spec} R\) of the Habiro chart is connected. Let \(P=\pi_1(X)^{(p)}\) and \(S_1=H^1_{\rm et}(X,\mathbf F_p)\). The standard affine theorem [Katz, Lemma 1.4.3 and consequence 1.4.4](https://www.numdam.org/item/10.5802/aif.1069.pdf#page=12) makes \(P\) free pro-\(p\), with rank \(\dim_{\mathbf F_p} S_1\), without a finite-rank hypothesis. On this actual scalar comparison it gives stronger marked statements than existence of unitriangular towers.

## Free lifts with the actual stable characters kept fixed

For any finite or countable family \((a_j)\) in the [stable scalar module](fermat_actual_habiro_stable_witt_module_20261210.md) whose reductions are independent, there is a **split surjection** from \(P\) onto the free pro-\(p\) group on that many generators whose abelianization coordinates are exactly the \(a_j\). More generally, for any pro-\(p\) group \(G\) and fixed continuous surjection \(\beta:P\to G^{\mathrm{ab}}\), there is a surjection \(P\to G\) inducing exactly \(\beta\).

Indeed a free pro-\(p\) group is projective in the pro-\(p\) category, so lift \(\beta\) along \(G\to G^{\mathrm{ab}}\). The image is compact, and no proper closed subgroup of \(G\) surjects onto its Frattini quotient: a proper closed subgroup has proper image in some finite \(p\)-group quotient, where a maximal subgroup contains that image. Maximal open subgroups of a pro-\(p\) group contain commutators. Thus the lift is onto.

For the first assertion, the free pro-\(p\) group on a finite or countable basis (converging to the identity in the infinite case) has abelianization \(\prod_j\mathbf Z_p\). The map with coordinates \(a_j\) is onto by independence modulo \(p\) on every finite subproduct and compactness. Projectivity of the free target splits the resulting epimorphism. If \(\ker\kappa_1\) is finite-dimensional, the single-site marks from the stable comparison produce a countably generated free retract in this way. It simultaneously parametrizes arbitrary finitely generated pro-\(p\) target shapes by taking quotients of free finite-rank retracts. No free pro-\(p\) quotient of rank at least two can be an epimorphic image of \(G_{\mathbf Q}\): abelianizing would require two independent stable \(\mathbf Z_p\) characters. This is a comparison obstruction, not a computation of the scalar rank.

The freeness input can also be seen from the [central lifting argument](fermat_actual_habiro_padic_heisenberg_towers_20261210.md): for a surjection \(H'\to H\) of finite \(p\)-groups, filter its kernel by successive central order-\(p\) subgroups in the ambient quotients. Each nontrivial normal subgroup of a finite \(p\)-group meets its center by the orbit count for conjugation. Every resulting torsor lift is unobstructed by affine Artin–Schreier \(H^2\)-vanishing. This gives the finite embedding-problem characterization of pro-\(p\) projectivity.

## Exact fibers for all finite p-groups, not only matrices

Suppose in this paragraph that \(P\) has finite rank \(d\). For a finite \(p\)-group \(H\), let \(C_H=[H,H]\) for fixed full abelian marks; the same theorem works with \(C_H=\Phi(H)\) for fixed Frattini marks. Put \(A_H=H/C_H\). Given a surjective mark \(P\to A_H\), the number of conjugacy classes of lifts to \(H\) is
\[
  |C_H|^d\frac{|Z(H)|}{|H|}.
\]
Each lift is surjective because \(C_H\subseteq\Phi(H)\). Choose a free basis of \(P\); each of its \(d\) images is chosen in a prescribed \(C_H\)-coset, independently. Conjugation preserves the abelian marking and has stabilizer exactly \(Z(H)\). This proves the count.

More generally suppose \(f:H'\twoheadrightarrow H\) has kernel \(K\), and prescribe compatible surjective marks into \(A_{H'}\) and \(A_H\) using the same choice of quotient type at both levels. Every conjugacy class downstairs has the **same** number of distinct children upstairs:
\[
 \boxed{\displaystyle
 \bigl|K\cap C_{H'}\bigr|^d\,
 \frac{|Z(H')|}{|K|\cdot |Z(H)|}.}
\]
Fix one representative downstairs. The map from \(C_{H'}\) onto \(C_H\) is surjective, for commutators by lifting both entries and for the Frattini group by lifting commutators and \(p\)th powers. Thus each generator's two compatible requirements, one in \(H\) and one in \(A_{H'}\), can be met, with exactly \(|K\cap C_{H'}|\) choices. Two lifts of that representative are conjugate exactly by some element of \(f^{-1}(Z(H))\); its action has stabilizer \(Z(H')\) since the upstairs image is all of \(H'\). This counts the children even when the center does **not** reduce onto the center downstairs.

Taking unitriangular congruence quotients recovers the fixed-superdiagonal counts; the formula also applies to arbitrary finite \(p\)-group towers with changing centers. A simple extreme shows why the center factor cannot be replaced by just the size of the central kernel: for \(H'=U_3(\mathbf F_p)\to H=\mathbf F_p^2\) the entire center downstairs has only the identity in the image of the center upstairs. For a fully marked rank-\(d\) source the formula gives \(p^{d-2}\) children, not \(p^d\).
