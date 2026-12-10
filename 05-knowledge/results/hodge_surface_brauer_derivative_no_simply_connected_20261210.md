# Integral Hodge on Severi–Brauer products: the same Brauer derivative over every complex surface

Let \(S\) be any connected smooth projective complex surface, \(K=\mathbb C(S)\), and let \(X\to S\) be a labeled fiber product of smooth Severi–Brauer schemes of degrees \(n_i\) and classes \(\alpha_i\in\operatorname{Br}(S)\). **No simple-connectivity, torsion-free-cohomology or geometric-genus assumption is needed.**

Write the fiber ring as \(\mathbb Z[x_i]/(x_i^{n_i})\). In codimension \(d\), an integral homogeneous fiber polynomial \(F\) of degree \(d\) lifts to an integral Hodge class exactly when
\[
 \boxed{\ \sum_i \alpha_i\partial_{x_i}F=0
       \ \text{ in }\operatorname{Br}(S)\otimes
          \mathbb Z[x_i]_{d-1}.\ } \tag{1}
\]
Use the unique representative with every exponent below \(n_i\); differentiation needs no truncation. Moreover the kernel of restriction to the fiber, on integral Hodge classes, is algebraic including its torsion. This extends the [simply connected torsion-filtration result](https://github.com/eliottcassidy2000/math/commit/abd689d3edbf38c7da4d7d984f480de5e016c4ca) by allowing a nonzero topological Brauer class as well as a nontrivial Hodge obstruction. They are two parts of the same coefficient in (1).

## 1. Integral topology and the coefficient read by a real surface

The Leray spectral sequence for \(X\to S\) has
\[
 E_2^{p,q}=H^p(S,\mathbb Z)\otimes H^q(X_s,\mathbb Z),
\]
since the projective transition groups fix the fiber cohomology. Its only possible nonzero differential is \(d_3\), as the fiber is even and the base has real dimension four. The degree-two generator on each factor transgresses to the topological Brauer obstruction \(\alpha_i^{\rm top}\in H^3(S,\mathbb Z)_{\rm tors}\). One sees this using local lifts of the projective transition maps: the triple-overlap scalars obstruct gluing the hyperplane line, and their exponential boundary is its integral transgression; choose signs consistently with hyperplane class. The same topological obstruction appears in [Bergh–Gorchinskiy–Larsen–Lunts on Severi–Brauer schemes](https://arxiv.org/abs/1709.00620). The differential is a derivation. The potential differential from base degree one into degree four vanishes, because every product with an \(\alpha_i^{\rm top}\) is torsion and \(H^4(S,\mathbb Z)\) is free. Thus:
- the integral fiber image is exactly the kernel of the derivative with coefficients \(\alpha_i^{\rm top}\);
- the even-degree filtration above it has full graded pieces \(H^2(S,\mathbb Z)\otimes H^{2d-2}(X_s,\mathbb Z)\) and \(H^4(S,\mathbb Z)\otimes H^{2d-4}(X_s,\mathbb Z)\).

For the second, Hodge part of the test, choose \(\eta_i\in H^2(S,\mathbb Z/n_i)\) by lifting the projective cocycle to \({\rm SL}_{n_i}\) locally. Finite-coefficient comparison identifies this with the Kummer lift of \(\alpha_i\); let \(\bar\eta_i\) be its image in \(H^2(S,\mathbb Q/\mathbb Z)\), sending \(1\bmod n_i\) to \(1/n_i\). The direct limit of the Kummer sequences gives
\[
 \operatorname{Pic}(S)\otimes\mathbb Q/\mathbb Z \longrightarrow
 H^2(S,\mathbb Q/\mathbb Z) \longrightarrow \operatorname{Br}(S)
 \longrightarrow 0 . \tag{2}
\]
The first image is exactly the reduction of \(\operatorname{NS}(S)_{\mathbb Q}\) from \(H^2(S,\mathbb Q)\).

Take as the rational hyperplane class \(u_i=c_1(T_{X_i/S})/n_i\), pulled to \(X\). These are algebraic rational classes restricting to the \(x_i\), so their powers give rational Leray–Hirsch, compatible with the Hodge structures and filtration. If \(\gamma\in H^{2d}(X,\mathbb Z)\) has fiber term \(F=\sum_{\mathbf k}f_{\mathbf k}x^{\mathbf k}\), write its rational expansion as \(F(u)+\sum_{|\mathbf l|=d-1}\gamma_{\mathbf l}u^{\mathbf l}\) plus terms of base degree four. Here \(\gamma_{\mathbf l}\in H^2(S,\mathbb Q)\) and all monomials are individually bounded by the fiber dimensions. We claim, **as an equality in \(H^2(S,\mathbb Q/\mathbb Z)\)**, that
\[
 \overline{\gamma_{\mathbf l}}=
    \sum_i (l_i+1)f_{\mathbf l+\mathbf e_i}\bar\eta_i .
 \tag{3}
\]
An absent coefficient is zero.

To prove (3), represent an arbitrary \(\mu\in H_2(S,\mathbb Z)\) by a continuous map \(g:\Sigma\to S\) from a closed oriented real surface, possibly disconnected. This includes torsion classes: an integral singular two-cycle can be laid out as oriented triangles with paired opposite edges, then normalize the vertices by separating the circles in each vertex link. The resulting surface carries the map and the given fundamental cycle. Over \(\Sigma\) all projective bundles lift topologically to vector bundles \(V_i\), since \(H^3(\Sigma,\mathbb Z)=0\). With the lines convention the integral hyperplane \(h_i=c_1(\mathcal O(1))\) there satisfies
\[
 g^*u_i=h_i+c_1(V_i)/n_i,\qquad
 g^*\eta_i=-c_1(V_i)\bmod n_i.
\]
The first identity is the relative tangent formula. The second is the determinant correction when local general linear transitions are normalized to special linear ones. In the integral projective-bundle basis on this pullback, the base-degree-two coefficient of \(h^{\mathbf l}\) in the pullback of \(\gamma\) is
\[
 g^*\gamma_{\mathbf l}
 + \sum_i (l_i+1)f_{\mathbf l+\mathbf e_i} c_1(V_i)/n_i .
\]
It is integral. Evaluating on \([\Sigma]\) gives (3) on \(\mu\); the universal coefficient theorem with the divisible group \(\mathbb Q/\mathbb Z\) makes these evaluations detect the entire class. In particular torsion two-cycles have not been dropped by first rationalizing the base.

## 2. The exact Hodge test and algebraic lower layers

If \(\gamma\) is Hodge, each \(\gamma_{\mathbf l}\) has type \((1,1)\) by the Hodge-compatible rational basis. Equation (3) and (2) give (1). Conversely (1) implies vanishing of the topological derivative, so start with some integral lift \(\gamma\) of \(F\) from Leray. By (3) and (2), each \(\gamma_{\mathbf l}\) differs from a rational Néron–Severi class by a class in the image of \(H^2(S,\mathbb Z)\). Indeed subtract a rational Néron–Severi class with the same reduction, and use the coefficient exact sequence. Correct all these integral differences independently by subtracting a class in the base-degree-two Leray filtration, whose indicated integral graded coefficients are arbitrary. The corrected lift is Hodge: its rational base-degree-two coefficients are now of type \((1,1)\), and its degree-four coefficients are automatically of type \((2,2)\). This establishes (1) in both directions, without a global integral hyperplane lift.

For a Hodge class of zero fiber term, its integral grade-two coefficients are Hodge divisor classes, including torsion, by Lefschetz \((1,1)\). Each line bundle class on \(S\) is a difference of two smooth divisor classes by sufficiently ample twisting and Bertini. Over each such curve all the Brauer classes split by Tsen and the injection of its Brauer group into that of its function field. The relative projective-bundle monomials on the inverse image of the curve therefore push forward to algebraic classes with the prescribed grade-two coefficient. This last assertion holds integrally: the pullback of the base divisor Thom class gives the Gysin map, which on the Leray graded terms is the ordinary base Gysin map times the fiber monomial. All grade-four classes lift by pushing fiber monomials over a point. Subtracting these lifts successively proves algebraicity of the kernel, including the torsion classes.

## 3. Consequence: the same sharp annihilator for every surface base

Identify \(\operatorname{Br}(S)\) with its image in \(\operatorname{Br}(K)\). For a finite subgroup \(B\) generated by Azumaya classes on \(S\), let \(I(D)\) be the gcd of degrees of extensions of \(K\) jointly splitting \(D\le B\). Define
\[
 E_B=\prod_p p^{\max_{j\ge0}\{v_p(I(B[p^j]))-j\}}.
\]
For all the products whose classes lie in \(B\), \(E_B\) kills every integral Hodge defect, and is sharp as a uniform annihilator. To check the algebraic bound, work \(p\)-locally and use a Smith basis of the multidegree lattice in the **ordinary** polynomial ring. For a monomial of raised powers \(k_i\) in that basis, (1) forces its coefficient to be divisible by \(p^j\), where \(p^j\) is the exponent of the scaled subgroup generated by \(p^{v_p(k_i)}\lambda_{i,p}\) for \(k_i>0\). Split only that subgroup, contained in \(B[p^j]\), by an extension of valuation at most \(j+v_p(E_B)\). Kill the relevant prime-to-\(p\) parts successively without adding \(p\)-valuation. By the [surface period–index theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/37FEECA08722B5BF91AA247D95E71B6E/S0010437X07003144a.pdf/div-class-title-twisted-sheaves-and-the-period-index-problem-div.pdf), each remaining multidegree obstruction has index dividing \(k_i\). Opposite twisted descent gives a bundle of that rank geometrically a sum of the same geometric line bundle; its top Chern class and powers give the desired monomial. Finite transfer, closure, and the algebraic lower-layer result then give the annihilation, as in the [earlier monomial transfer](https://github.com/eliottcassidy2000/math/commit/abd689d3edbf38c7da4d7d984f480de5e016c4ca).

For sharpness, in fiber codimension the top monomial has exponent \(n_i-1\) in each variable, so (1) allows precisely multiples of the exponent of the Brauer span (\(n_i\alpha_i=0\)). Algebraic lifts restrict to zero cycles on the generic fiber, whose degrees generate exactly \(I(\text{span})\) since its closed points split every factor. Conversely take closures of these points. The exact top defect is consequently cyclic of order \(I(\text{span})/\exp(\text{span})\). Choose products realizing \(B[p^j]\) from tensor products and opposites of Azumaya representatives to attain each prime exponent in the uniform bound.

In particular every such product over an **Enriques surface** satisfies integral Hodge, since [its Brauer group is cyclic of order two](https://www.iag.uni-hannover.de/fileadmin/iag/homepages/schreieder/publications/10.4171_jems_1419.pdf#page=4) and surface period equals index. The same applies to any cyclic span, and the earlier triple-linkage sufficient condition on the 2-primary part extends unchanged. This does not apply to products of an Enriques surface with a positive-genus curve, where the fiber has odd cohomology and [integral failures are known](https://arxiv.org/abs/1802.01845). It is a special-family result, not the general rational Hodge conjecture.

The [Habiro discussion on keeping full integral readouts before reducing](https://app.slack.com/archives/C0CR5PHT4LR/p1796931361660859) suggested evaluating on torsion two-cycles explicitly. The actual comparison here is (3), not an analogy between the two geometries.
